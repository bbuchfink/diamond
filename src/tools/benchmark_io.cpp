/****
DIAMOND protein sequence aligner
Copyright (C) 2012-2026 Benjamin J. Buchfink

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <http://www.gnu.org/licenses/>.
****/
// SPDX-License-Identifier: GPL-3.0-or-later

// File system I/O benchmark for the current working directory.
//
// All I/O goes through the page cache, like DIAMOND's own file access, but the cache is kept from
// distorting the results:
// - The sequential write is timed including a flush, so all data has reached the device.
// - Before each read test the file is evicted from the cache, and the eviction is verified. This only
//   drops clean pages, hence requires the preceding flush.
// - The random reads never access the same page twice and are done with readahead disabled.
// - The random reads are done using both positional reads and a memory mapping. The mapping is created
//   after the eviction, since mapped pages can't be evicted, and each access causes a major page fault.
//
//                      Linux                                  Windows
// Flush                fdatasync()                            FlushFileBuffers()
// Eviction             posix_fadvise(POSIX_FADV_DONTNEED)     opening the file using FILE_FLAG_NO_BUFFERING
// Check of eviction    mincore()                              latency of sample reads
// Positional read      pread()                                ReadFile() with offset in OVERLAPPED
// Memory mapping       mmap()                                 MapViewOfFile()
// Disabling readahead  POSIX_FADV_RANDOM, MADV_RANDOM         FILE_FLAG_RANDOM_ACCESS (not for mappings)
//
// Windows always reads a cluster of pages for a page fault on a mapping, so the accesses are spaced such
// that no page is read by the fault on another one.
// Caches below the OS (RAID controller, hypervisor, network file server) can't be controlled from here.

#include "basic/config.h"
#include "util/log_stream.h"

#if defined(__linux__) || defined(_WIN32)

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <iomanip>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>
#ifdef _WIN32
#include <system_error>
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/statvfs.h>
#include <unistd.h>
#endif

using std::endl;
using std::runtime_error;
using std::string;
using std::vector;
using std::chrono::duration;
using std::chrono::steady_clock;

namespace Benchmark {

namespace {

constexpr int64_t FILE_SIZE = int64_t(2) << 30;
constexpr int64_t SEQ_BLOCK = int64_t(4) << 20;
constexpr int64_t RANDOM_READ_SIZE = 1024;
constexpr int64_t MAX_RANDOM_READS_ST = 20000;
constexpr double MAX_RANDOM_SECONDS = 10;

static_assert(FILE_SIZE % SEQ_BLOCK == 0, "File size must be a multiple of the block size");

double seconds_since(steady_clock::time_point t) {
	return duration<double>(steady_clock::now() - t).count();
}

void warn_cached(double fraction) {
	*message_stream << "Warning: " << std::lround(fraction * 100)
		<< "% of the file could not be evicted from the page cache, the following result is inflated." << endl;
}

#ifdef _WIN32

constexpr const char* READ_NAME = "ReadFile";
constexpr const char* MMAP_NAME = "MapViewOfFile";
// Pages read by a page fault on a mapping, starting at the faulting page.
constexpr int64_t MMAP_FAULT_PAGES = 8;

string sys_error(const char* op, DWORD err = GetLastError()) {
	return string(op) + ": " + std::system_category().message((int)err);
}

int64_t get_page_size() {
	SYSTEM_INFO info;
	GetSystemInfo(&info);
	return info.dwPageSize;
}

double free_disk_space() {
	ULARGE_INTEGER available;
	if (!GetDiskFreeSpaceExA(nullptr, &available, nullptr, nullptr))
		throw runtime_error(sys_error("GetDiskFreeSpaceEx"));
	return (double)available.QuadPart;
}

struct Handle {
	explicit Handle(HANDLE h) :
		h(h)
	{}
	~Handle() {
		close();
	}
	void close() {
		if (h != INVALID_HANDLE_VALUE)
			CloseHandle(h);
		h = INVALID_HANDLE_VALUE;
	}
	Handle(Handle&& other) noexcept :
		h(other.h)
	{
		other.h = INVALID_HANDLE_VALUE;
	}
	Handle(const Handle&) = delete;
	Handle& operator=(const Handle&) = delete;
	HANDLE h;
};

HANDLE open_file(const string& name, DWORD access, DWORD disposition, DWORD flags) {
	const HANDLE h = CreateFileA(name.c_str(), access, FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE, nullptr, disposition, flags, nullptr);
	if (h == INVALID_HANDLE_VALUE)
		throw runtime_error(sys_error("CreateFile"));
	return h;
}

// Deleted by the OS when the owner handle is closed, so the space is released however the process terminates.
// The owner handle is unbuffered, as an open buffered handle would prevent the eviction from the cache.
struct TempFile {
	TempFile() :
		name("diamond-benchmark-" + std::to_string(GetCurrentProcessId()) + "-" + std::to_string(GetTickCount64()) + ".tmp"),
		owner(open_file(name, GENERIC_READ | DELETE, CREATE_NEW, FILE_FLAG_NO_BUFFERING | FILE_FLAG_DELETE_ON_CLOSE)),
		writer(open_file(name, GENERIC_WRITE, OPEN_EXISTING, FILE_FLAG_SEQUENTIAL_SCAN))
	{}
	const string name;
	Handle owner, writer;
};

void write_all(TempFile& file, const char* ptr, int64_t n) {
	while (n > 0) {
		DWORD r;
		if (!WriteFile(file.writer.h, ptr, (DWORD)std::min(n, SEQ_BLOCK), &r, nullptr))
			throw runtime_error(sys_error("WriteFile"));
		ptr += r;
		n -= r;
	}
}

void sync(TempFile& file) {
	if (!FlushFileBuffers(file.writer.h))
		throw runtime_error(sys_error("FlushFileBuffers"));
}

// Each thread needs its own reader, since the OS serializes all I/O on a synchronous handle.
struct Reader {
	Reader(const TempFile& file, bool random) :
		handle(open_file(file.name, GENERIC_READ, OPEN_EXISTING, random ? FILE_FLAG_RANDOM_ACCESS : FILE_FLAG_SEQUENTIAL_SCAN))
	{}
	void operator()(char* ptr, int64_t n, int64_t offset) const {
		while (n > 0) {
			OVERLAPPED pos = {};
			pos.Offset = (DWORD)offset;
			pos.OffsetHigh = (DWORD)(offset >> 32);
			DWORD r;
			if (!ReadFile(handle.h, ptr, (DWORD)std::min(n, SEQ_BLOCK), &r, &pos))
				throw runtime_error(sys_error("ReadFile"));
			if (r == 0)
				throw runtime_error("ReadFile: unexpected end of file");
			ptr += r;
			n -= r;
			offset += r;
		}
	}
	Handle handle;
};

// Read-only mapping of the whole file. Note that an I/O error on access raises EXCEPTION_IN_PAGE_ERROR.
struct Mapping {
	Mapping(const TempFile& file) :
		ptr(nullptr)
	{
		// The view keeps the file and the section open.
		const Handle handle(open_file(file.name, GENERIC_READ, OPEN_EXISTING, FILE_FLAG_RANDOM_ACCESS));
		const HANDLE section = CreateFileMappingA(handle.h, nullptr, PAGE_READONLY, 0, 0, nullptr);
		if (section == nullptr)
			throw runtime_error(sys_error("CreateFileMapping"));
		ptr = (const char*)MapViewOfFile(section, FILE_MAP_READ, 0, 0, 0);
		const DWORD err = GetLastError();
		CloseHandle(section);
		if (ptr == nullptr)
			throw runtime_error(sys_error("MapViewOfFile", err));
	}
	~Mapping() {
		UnmapViewOfFile(ptr);
	}
	Mapping(const Mapping&) = delete;
	Mapping& operator=(const Mapping&) = delete;
	const char* ptr;
};

// Windows does not expose the cache residency of file pages, so it is estimated from the latency of reading
// a small random sample. A cached read takes a few microseconds, much less than an access to a device.
double cached_fraction(const TempFile& file, int64_t page_size) {
	constexpr int SAMPLES = 256;
	constexpr double MAX_CACHED_SECONDS = 10e-6;
	const Reader read(file, true);
	std::random_device seed;
	std::mt19937_64 rng(seed());
	std::uniform_int_distribution<int64_t> page(0, FILE_SIZE / page_size - 1);
	char buf[RANDOM_READ_SIZE];
	int cached = 0;
	for (int i = 0; i < SAMPLES; ++i) {
		const int64_t offset = page(rng) * page_size;
		const steady_clock::time_point t = steady_clock::now();
		read(buf, RANDOM_READ_SIZE, offset);
		if (seconds_since(t) < MAX_CACHED_SECONDS)
			++cached;
	}
	return (double)cached / SAMPLES;
}

// Opening a file for unbuffered access purges it from the cache, provided that no buffered handles or
// mappings of it exist.
void evict(TempFile& file, int64_t page_size) {
	constexpr int ATTEMPTS = 5;
	file.writer.close();
	double cached = 0;
	for (int i = 0; i < ATTEMPTS; ++i) {
		// Other processes like virus scanners may temporarily hold the file open.
		if (i > 0)
			std::this_thread::sleep_for(std::chrono::milliseconds(200));
		Handle(open_file(file.name, GENERIC_READ, OPEN_EXISTING, FILE_FLAG_NO_BUFFERING));
		cached = cached_fraction(file, page_size);
		// Tolerance for the inaccuracy of the estimate.
		if (cached <= 0.05)
			return;
	}
	warn_cached(cached);
}

// Keeps the compiler from eliminating writes to the buffer.
void do_not_optimize(const char* buf) {
	static thread_local const char* volatile sink;
	sink = buf;
	std::atomic_signal_fence(std::memory_order_seq_cst);
}

#else

constexpr const char* READ_NAME = "pread";
constexpr const char* MMAP_NAME = "mmap";
constexpr int64_t MMAP_FAULT_PAGES = 1;

string sys_error(const char* op, int err = errno) {
	return string(op) + ": " + strerror(err);
}

int64_t get_page_size() {
	return sysconf(_SC_PAGESIZE);
}

double free_disk_space() {
	struct statvfs fs;
	if (statvfs(".", &fs) != 0)
		throw runtime_error(sys_error("statvfs"));
	return (double)fs.f_bavail * fs.f_frsize;
}

// Unlinked right after creation, so the space is released however the process terminates.
struct TempFile {
	TempFile() {
		char name[] = "./diamond-benchmark-XXXXXX";
		fd = mkstemp(name);
		if (fd < 0)
			throw runtime_error(sys_error("mkstemp"));
		if (unlink(name) != 0) {
			const string msg = sys_error("unlink");
			close(fd);
			throw runtime_error(msg);
		}
	}
	~TempFile() {
		close(fd);
	}
	TempFile(const TempFile&) = delete;
	TempFile& operator=(const TempFile&) = delete;
	int fd;
};

void write_all(TempFile& file, const char* ptr, int64_t n) {
	while (n > 0) {
		const ssize_t r = write(file.fd, ptr, n);
		if (r < 0) {
			if (errno == EINTR)
				continue;
			throw runtime_error(sys_error("write"));
		}
		ptr += r;
		n -= r;
	}
}

void sync(TempFile& file) {
	if (fdatasync(file.fd) != 0)
		throw runtime_error(sys_error("fdatasync"));
}

struct Reader {
	Reader(const TempFile& file, bool random) :
		fd(file.fd)
	{
		const int r = posix_fadvise(fd, 0, 0, random ? POSIX_FADV_RANDOM : POSIX_FADV_SEQUENTIAL);
		if (r != 0)
			throw runtime_error(sys_error("posix_fadvise", r));
	}
	void operator()(char* ptr, int64_t n, int64_t offset) const {
		while (n > 0) {
			const ssize_t r = pread(fd, ptr, n, offset);
			if (r < 0) {
				if (errno == EINTR)
					continue;
				throw runtime_error(sys_error("pread"));
			}
			if (r == 0)
				throw runtime_error("pread: unexpected end of file");
			ptr += r;
			n -= r;
			offset += r;
		}
	}
	const int fd;
};

// Read-only mapping of the whole file with readahead disabled. Note that an I/O error on access raises SIGBUS.
struct Mapping {
	Mapping(const TempFile& file) :
		ptr((const char*)mmap(nullptr, FILE_SIZE, PROT_READ, MAP_SHARED, file.fd, 0))
	{
		if (ptr == MAP_FAILED)
			throw runtime_error(sys_error("mmap"));
		if (madvise((void*)ptr, FILE_SIZE, MADV_RANDOM) != 0) {
			const string msg = sys_error("madvise");
			munmap((void*)ptr, FILE_SIZE);
			throw runtime_error(msg);
		}
	}
	~Mapping() {
		munmap((void*)ptr, FILE_SIZE);
	}
	Mapping(const Mapping&) = delete;
	Mapping& operator=(const Mapping&) = delete;
	const char* const ptr;
};

double cached_fraction(int fd, int64_t page_size) {
	void* p = mmap(nullptr, FILE_SIZE, PROT_READ, MAP_SHARED, fd, 0);
	if (p == MAP_FAILED)
		throw runtime_error(sys_error("mmap"));
	vector<unsigned char> resident(FILE_SIZE / page_size);
	const int r = mincore(p, FILE_SIZE, resident.data());
	const int err = errno;
	munmap(p, FILE_SIZE);
	if (r != 0)
		throw runtime_error(sys_error("mincore", err));
	return (double)std::count_if(resident.begin(), resident.end(), [](unsigned char c) { return c & 1; }) / resident.size();
}

void evict(TempFile& file, int64_t page_size) {
	const int r = posix_fadvise(file.fd, 0, 0, POSIX_FADV_DONTNEED);
	if (r != 0)
		throw runtime_error(sys_error("posix_fadvise", r));
	const double cached = cached_fraction(file.fd, page_size);
	if (cached > 0.01)
		warn_cached(cached);
}

// Keeps the compiler from eliminating writes to the buffer.
void do_not_optimize(const char* buf) {
	asm volatile("" : : "r"(buf) : "memory");
}

#endif

void print_throughput(const char* name, double seconds) {
	std::ostringstream ss;
	ss << std::fixed << std::setprecision(1) << name << FILE_SIZE / seconds / 1e6 << " MB/s";
	*message_stream << ss.str() << endl;
}

void sequential_write(TempFile& file, int64_t page_size) {
	// Random data, with each page made unique, to defeat compression and deduplication by the file system.
	vector<uint64_t> buf(SEQ_BLOCK / sizeof(uint64_t));
	std::mt19937_64 rng(1);
	std::generate(buf.begin(), buf.end(), std::ref(rng));
	const size_t words_per_page = page_size / sizeof(uint64_t);

	const steady_clock::time_point t = steady_clock::now();
	for (int64_t offset = 0; offset < FILE_SIZE; offset += SEQ_BLOCK) {
		for (size_t i = 0; i < buf.size(); i += words_per_page)
			buf[i] = offset + i;
		write_all(file, (const char*)buf.data(), SEQ_BLOCK);
	}
	sync(file);
	print_throughput("Sequential write:\t\t", seconds_since(t));
}

void sequential_read(const TempFile& file) {
	vector<char> buf(SEQ_BLOCK);
	const Reader read(file, false);
	const steady_clock::time_point t = steady_clock::now();
	for (int64_t offset = 0; offset < FILE_SIZE; offset += SEQ_BLOCK)
		read(buf.data(), SEQ_BLOCK, offset);
	print_throughput("Sequential read:\t\t", seconds_since(t));
}

// Reads from each of the pages in [begin, end) once, stopping early when the time limit is reached.
// make_read() is called once by each thread and shall return a function read(buf, n, offset) that copies n bytes
// at the given file offset into buf.
template<typename MakeRead>
void random_read(const char* name, const MakeRead& make_read, const int64_t* begin, const int64_t* end, int64_t page_size, int thread_count) {
	const int64_t n = end - begin;
	std::atomic<int64_t> next(0), done(0);
	std::atomic<bool> stop(false);
	vector<string> errors(thread_count);
	const steady_clock::time_point t = steady_clock::now();

	auto worker = [&](int thread_id) {
		int64_t count = 0;
		try {
			const auto read = make_read();
			char buf[RANDOM_READ_SIZE];
			std::minstd_rand rng(thread_id + 1);
			std::uniform_int_distribution<int64_t> slot(0, page_size / RANDOM_READ_SIZE - 1);
			int64_t i;
			while (!stop && (i = next++) < n) {
				read(buf, RANDOM_READ_SIZE, begin[i] * page_size + slot(rng) * RANDOM_READ_SIZE);
				++count;
				if (seconds_since(t) > MAX_RANDOM_SECONDS)
					stop = true;
			}
		}
		catch (std::exception& e) {
			errors[thread_id] = e.what();
			stop = true;
		}
		done += count;
	};

	vector<std::thread> threads;
	for (int i = 0; i < thread_count; ++i)
		threads.emplace_back(worker, i);
	for (std::thread& th : threads)
		th.join();
	const double seconds = seconds_since(t);
	for (const string& e : errors)
		if (!e.empty())
			throw runtime_error(e);

	std::ostringstream ss;
	ss << std::fixed << std::setprecision(1) << "Random " << name << " (1024 bytes, " << thread_count << "T):\t"
		<< std::setprecision(0) << done / seconds << " IOPS, "
		<< std::setprecision(1) << done * RANDOM_READ_SIZE / seconds / 1e6 << " MB/s, "
		<< seconds * thread_count / done * 1e6 << " us mean latency";
	*message_stream << ss.str() << endl;
}

// Runs the test single- and multithreaded, accessing only pages whose number is a multiple of stride.
template<typename MakeRead>
void random_reads(const char* name, const MakeRead& make_read, int64_t page_size, int64_t stride) {
	vector<int64_t> pages(FILE_SIZE / page_size / stride);
	for (size_t i = 0; i < pages.size(); ++i)
		pages[i] = i * stride;
	std::shuffle(pages.begin(), pages.end(), std::mt19937_64(2));
	// The two tests use disjoint sets of pages, so the second one does not hit pages cached by the first.
	const int64_t* const begin = pages.data(), * const end = begin + pages.size();
	const int64_t* const split = begin + std::min(MAX_RANDOM_READS_ST, (int64_t)pages.size() / 2);
	random_read(name, make_read, begin, split, page_size, 1);
	if (config.threads_ > 1)
		random_read(name, make_read, split, end, page_size, config.threads_);
}

}

void io() {
	try {
		if (free_disk_space() < 2.0 * FILE_SIZE)
			throw runtime_error("not enough free disk space in the current directory");

		const int64_t page_size = get_page_size();
		*message_stream << "File system I/O in current directory (" << (FILE_SIZE >> 30) << " GiB file, page cache effects excluded)" << endl;
		TempFile file;
		sequential_write(file, page_size);

		evict(file, page_size);
		sequential_read(file);

		evict(file, page_size);
		random_reads(READ_NAME, [&]() { return Reader(file, true); }, page_size, 1);

		evict(file, page_size);
		const Mapping mapping(file);
		random_reads(MMAP_NAME, [&]() {
			return [&](char* buf, int64_t n, int64_t offset) {
				memcpy(buf, mapping.ptr + offset, n);
				do_not_optimize(buf);
			};
		}, page_size, MMAP_FAULT_PAGES);
	}
	catch (std::exception& e) {
		*message_stream << "I/O benchmark aborted: " << e.what() << endl;
	}
}

}

#else

namespace Benchmark {

void io() {
	*message_stream << "I/O benchmark is only supported on Linux and Windows." << std::endl;
}

}

#endif
