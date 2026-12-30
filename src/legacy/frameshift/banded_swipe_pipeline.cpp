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

#include <algorithm>
#include <atomic>
#include <climits>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <thread>
#include <vector>
#include "pipeline.h"
#include "align/def.h"
#include "dp/dp.h"
#include "util/geo/interval_partition.h"
#include "util/intrin.h"

using std::thread;
using std::list;
using std::max;
using std::atomic;
using std::endl;
using std::vector;

namespace ExtensionPipeline { namespace BandedSwipe {

static bool full_matrix(::Extension::Mode mode)
{
	return mode == ::Extension::Mode::REF || mode == ::Extension::Mode::REFV;
}

struct Target : public ::Target
{

	void ungapped_stage(QueryMapper &mapper)
	{
		vector<SeedHit>::iterator hits = mapper.seed_hits.begin() + begin, hits_end = mapper.seed_hits.begin() + end;
		top_hit = hits[0];
		for (vector<SeedHit>::iterator i = hits + 1; i < hits_end; ++i)
			if (i->ungapped.score > top_hit.ungapped.score)
				top_hit = *i;
		filter_score = top_hit.ungapped.score;
	}

	Interval ungapped_query_range(int query_dna_len) const
	{
		const Frame f = Frame(top_hit.frame_);
		const int i0 = std::max((int)top_hit.query_pos_ - (int)top_hit.subject_pos_, 0),
			i1 = std::min((int)top_hit.query_pos_ + (int)subject.length() - (int)top_hit.subject_pos_, f.length(query_dna_len));
		return TranslatedPosition::absolute_interval(TranslatedPosition(i0, f), TranslatedPosition(i1, f), query_dna_len);
	}

	void add_strand(QueryMapper &mapper, vector<DpTarget> &v, vector<SeedHit>::iterator begin, vector<SeedHit>::iterator end, int target_idx)
	{
		if (end == begin) return;
		const int band = config.padding, d_min = -int(subject.length() - 1), d_max = int(mapper.query_seq(0).length() - 1);
		if (full_matrix(mapper.metadata.extension_mode)) {
			v.emplace_back(subject, subject.length(), d_min, d_max, target_idx, 0);
			return;
		}
		vector<SeedHit>::iterator i = begin;
		int d0 = std::max(i->diagonal() - band, d_min), d1 = std::min(i->diagonal() + band, d_max);
		++i;
		for (; i < end; ++i) {
			if (i->diagonal() - d1 <= band) {
				d1 = std::min(i->diagonal() + band, d_max);
			}
			else {
				//v.emplace_back(subject, subject.length(), d0, d1, Interval(), 0, target_idx, 0); // set cols here?
				v.emplace_back(subject, subject.length(), d0, d1, target_idx, 0); // set cols here?
				d0 = std::max(i->diagonal() - band, d_min);
				d1 = std::min(i->diagonal() + band, d_max);
			}
		}
		//v.emplace_back(subject, subject.length(), d0, d1, Interval(), 0, target_idx, 0);
		v.emplace_back(subject, subject.length(), d0, d1, target_idx, 0);
	}

	void add(QueryMapper &mapper, vector<DpTarget> &vf, vector<DpTarget> &vr, int target_idx)
	{
		vector<SeedHit>::iterator hits = mapper.seed_hits.begin() + begin, hits_end = mapper.seed_hits.begin() + end;
		Strand strand = top_hit.strand();
		if(mapper.target_parallel)
			std::stable_sort(hits, hits_end, SeedHit::compare_diag_strand);
		else
			std::stable_sort(hits, hits_end, SeedHit::compare_diag_strand2);

		const auto it = find_if(hits, hits_end, [](const SeedHit &x) { return x.strand() == REVERSE; });
		//if(strand == FORWARD || mapper.target_parallel)
			add_strand(mapper, vf, hits, it, target_idx);
		//if (strand == REVERSE || mapper.target_parallel)
			add_strand(mapper, vr, it, hits_end, target_idx);

		//const int d = hits[0].diagonal();
		//const DpTarget t(subject, std::max(d - 32, -int(subject.length() - 1)), std::min(d + 32, int(mapper.query_seq(0).length() - 1)), &hsps, subject_id);		
	}

	void set_filter_score()
	{
		filter_score = 0;
		filter_evalue = DBL_MAX;
		for (list<Hsp>::const_iterator i = hsps.begin(); i != hsps.end(); ++i) {
			filter_score = std::max(filter_score, (int)i->score);
			filter_evalue = std::min(filter_evalue, i->evalue);
		}
	}

	void reset()
	{
		hsps.clear();
	}

	void finish(QueryMapper &mapper)
	{
		inner_culling();
		if (config.frame_shift)
			return;
		for (list<Hsp>::iterator i = hsps.begin(); i != hsps.end(); ++i)
			i->query_source_range = TranslatedPosition::absolute_interval(TranslatedPosition(i->query_range.begin_, Frame(i->frame)), TranslatedPosition(i->query_range.end_, Frame(i->frame)), mapper.source_query_len);
	}

	bool is_outranked(const IntervalPartition &ip, int source_query_len, double rr) const
	{
		const Interval r = ungapped_query_range(source_query_len);
		const int len = r.length();
		if (len <= 0)
			return false;
		if (config.toppercent.blank()) {
			const int min_score = int((double)filter_score / rr);
			return (double)ip.covered(r, min_score, IntervalPartition::MinScore()) / len * 100.0 >= config.query_range_cover;
		}
		else {
			const int min_score = int((double)filter_score / rr / (1.0 - config.toppercent / 100.0));
			return (double)ip.covered(r, min_score, IntervalPartition::MaxScore()) / len * 100.0 >= config.query_range_cover;
		}
	}

};

namespace {

static inline void prefetch_read_nta(const void* p) noexcept {
#if defined(__GNUC__) || defined(__clang__)
	__builtin_prefetch(p, 0, 0);
#elif defined(_MSC_VER) && (defined(_M_AMD64) || defined(_M_IX86))
	_mm_prefetch(static_cast<const char*>(p), _MM_HINT_NTA);
#else
	(void)p;
#endif
}

static inline void prefetch_write_nta(const void* p) noexcept {
#if defined(__GNUC__) || defined(__clang__)
	__builtin_prefetch(p, 1, 0);
#elif defined(_MSC_VER) && (defined(_M_AMD64) || defined(_M_IX86))
	_mm_prefetch(static_cast<const char*>(p), _MM_HINT_NTA);
#else
	(void)p;
#endif
}

static inline int top_min_score(int32_t score, double rr, double top_factor) noexcept {
	const double v = (double)score / rr / top_factor;
	if (v >= (double)INT_MAX)
		return INT_MAX;
	if (v <= (double)INT_MIN)
		return INT_MIN;
	return (int)v;
}

struct alignas(16) TargetEntry16 {
	Target* ptr;
	int32_t score;
	uint16_t begin;
	uint16_t end;
};

struct alignas(16) TargetEntry32 {
	Target* ptr;
	int32_t begin;
	int32_t end;
};

struct TargetEntry {
	Target* ptr;
	int32_t score;
	uint32_t subject_block_id;
	int32_t begin;
	int32_t end;
};

struct AcceptedInterval {
	int32_t score;
	int32_t begin;
	int32_t end;
};

struct DeleteRing {
	static constexpr size_t SIZE = 32;
	static constexpr size_t MASK = SIZE - 1;
	Target* ring[SIZE];
	size_t count = 0;

	inline void push(Target* ptr) {
		prefetch_write_nta(ptr);
		if (count >= SIZE)
			delete ring[count & MASK];
		ring[count & MASK] = ptr;
		++count;
	}

	inline void drain() {
		const size_t n_pend = count < SIZE ? count : SIZE;
		for (size_t k = 0; k < n_pend; ++k)
			delete ring[k];
		count = 0;
	}
};

struct BitWord {
	uint64_t bits;
	uint32_t prefix;
	uint32_t pad;
};

// Monotone per-base coverage bitmask with prefix popcounts for --top (MaxScore)
// range ranking. Because targets are processed in descending filter_score order
// and min_score = int(score / rr / top_factor) decreases monotonically, the set
// of query coordinates with max_score >= min_score only grows.
struct BitCoverage {
	int max_pos = 0;
	int num_words = 0;
	int dirty_min_word = 0;
	uint32_t total_covered = 0;
	vector<BitWord> words;

	void init(int query_len) {
		max_pos = query_len > 0 ? query_len : 0;
		num_words = (max_pos + 63) >> 6;
		dirty_min_word = num_words;
		total_covered = 0;
		const size_t needed = (size_t)num_words + 1;
		if (words.size() < needed)
			words.resize(needed);
		std::memset(words.data(), 0, needed * sizeof(BitWord));
	}

	void mark_covered(int begin, int end) {
		if (begin >= end)
			return;

		const int w0 = begin >> 6;
		const int b0 = begin & 63;
		const int w1 = (end - 1) >> 6;
		const int b1 = (end - 1) & 63;
		const uint64_t mask0 = ~0ULL << b0;
		const uint64_t mask1 = ~0ULL >> (63 - b1);

		if (w0 == w1) {
			const uint64_t old = words[w0].bits;
			const uint64_t nw = old | (mask0 & mask1);
			if (nw != old) {
				words[w0].bits = nw;
				if (w0 < dirty_min_word)
					dirty_min_word = w0;
			}
			return;
		}

		{
			const uint64_t old = words[w0].bits;
			const uint64_t nw = old | mask0;
			if (nw != old) {
				words[w0].bits = nw;
				if (w0 < dirty_min_word)
					dirty_min_word = w0;
			}
		}
		for (int w = w0 + 1; w < w1; ++w) {
			if (words[w].bits != ~0ULL) {
				words[w].bits = ~0ULL;
				if (w < dirty_min_word)
					dirty_min_word = w;
			}
		}
		{
			const uint64_t old = words[w1].bits;
			const uint64_t nw = old | mask1;
			if (nw != old) {
				words[w1].bits = nw;
				if (w1 < dirty_min_word)
					dirty_min_word = w1;
			}
		}
	}

	void flush() {
		if (dirty_min_word >= num_words)
			return;
		BitWord* wptr = words.data();
		uint32_t acc = wptr[dirty_min_word].prefix;
		for (int w = dirty_min_word; w < num_words; ++w) {
			acc += (uint32_t)popcount64(wptr[w].bits);
			wptr[w + 1].prefix = acc;
		}
		dirty_min_word = num_words;
		total_covered = acc;
	}

	int count_covered(int begin, int end) const {
		const BitWord* wptr = words.data();
		const int w0 = begin >> 6;
		const int b0 = begin & 63;
		const int w1 = end >> 6;
		const int b1 = end & 63;
		const uint32_t c0 = wptr[w0].prefix + (uint32_t)popcount64(wptr[w0].bits & ((1ULL << b0) - 1));
		const uint32_t c1 = wptr[w1].prefix + (uint32_t)popcount64(wptr[w1].bits & ((1ULL << b1) - 1));
		return (int)(c1 - c0);
	}
};

struct RankingScratch {
	static constexpr int32_t FAST_HIST_SIZE = 4096;
	uint32_t fast_hist[FAST_HIST_SIZE] = {};
	vector<TargetEntry16> entries16;
	vector<TargetEntry16> sorted_entries16;
	vector<TargetEntry32> entries32;
	vector<TargetEntry32> sorted_entries32;
	vector<int32_t> scores32;
	vector<TargetEntry> entries;
	vector<TargetEntry> sorted_entries;
	vector<uint32_t> counts;
	vector<AcceptedInterval> accepted_queue;
	BitCoverage cov;

	void trim_if_huge() {
		constexpr size_t MAX_CAP = 2097152;
		constexpr size_t MAX_COV_WORDS = 65536;
		if (entries16.capacity() > MAX_CAP) {
			vector<TargetEntry16>().swap(entries16);
			vector<TargetEntry16>().swap(sorted_entries16);
		}
		if (entries32.capacity() > MAX_CAP) {
			vector<TargetEntry32>().swap(entries32);
			vector<TargetEntry32>().swap(sorted_entries32);
			vector<int32_t>().swap(scores32);
		}
		if (entries.capacity() > MAX_CAP) {
			vector<TargetEntry>().swap(entries);
			vector<TargetEntry>().swap(sorted_entries);
		}
		if (accepted_queue.capacity() > MAX_CAP) {
			vector<AcceptedInterval>().swap(accepted_queue);
		}
		if (cov.words.capacity() > MAX_COV_WORDS) {
			vector<BitWord>().swap(cov.words);
		}
	}
};

thread_local RankingScratch tls_scratch;

template <typename EntryT>
size_t run_bucketed_coverage(
	const EntryT* sorted,
	const uint32_t* counts,
	size_t range,
	int32_t min_sc,
	int32_t max_sc,
	int qlen,
	double rr,
	double top_factor,
	double query_range_cover,
	RankingScratch& sc,
	vector<::Target*>& raw_targets)
{
	const int min_possible_threshold = top_min_score(min_sc, rr, top_factor);
	const bool is_cover_50 = (query_range_cover == 50.0);
	const bool zero_outranks = (0.0 >= query_range_cover);
	const bool hundred_outranks = (100.0 >= query_range_cover);

	BitCoverage& cov = sc.cov;
	cov.init(qlen);
	vector<AcceptedInterval>& q = sc.accepted_queue;
	q.clear();
	size_t q_head = 0;
	size_t write_idx = 0;
	size_t idx = 0;
	DeleteRing del_ring;

	for (size_t b = 0; b < range; ++b) {
		const size_t bucket_end = counts[b];
		if (idx == bucket_end)
			continue;
		const int32_t score = max_sc - (int32_t)b;
		const int min_score = top_min_score(score, rr, top_factor);
		while (q_head < q.size() && q[q_head].score >= min_score) {
			cov.mark_covered(q[q_head].begin, q[q_head].end);
			++q_head;
		}
		cov.flush();

		if (cov.total_covered == 0 && min_score > 0 && score < min_score && !zero_outranks) {
			if (score >= min_possible_threshold) {
				for (; idx < bucket_end; ++idx) {
					const EntryT& e = sorted[idx];
					raw_targets[write_idx++] = e.ptr;
					if (e.end > e.begin)
						q.push_back(AcceptedInterval{score, (int32_t)e.begin, (int32_t)e.end});
				}
			}
			else {
				for (; idx < bucket_end; ++idx)
					raw_targets[write_idx++] = sorted[idx].ptr;
			}
			continue;
		}

		const bool push_q = (score < min_score && score >= min_possible_threshold);
		if (is_cover_50 && min_score > 0 && cov.total_covered > 0 && score < min_score) {
			if (!push_q) {
				for (; idx < bucket_end; ++idx) {
					const EntryT& e = sorted[idx];
					const int eb = (int)e.begin;
					const int ee = (int)e.end;
					const int len = ee - eb;
					const int covered = cov.count_covered(eb, ee);
					if (covered > 0 && (int64_t)covered * 2 >= (int64_t)len) {
						del_ring.push(e.ptr);
					}
					else {
						raw_targets[write_idx++] = e.ptr;
					}
				}
			}
			else {
				for (; idx < bucket_end; ++idx) {
					const EntryT& e = sorted[idx];
					const int eb = (int)e.begin;
					const int ee = (int)e.end;
					const int len = ee - eb;
					const int covered = cov.count_covered(eb, ee);
					if (covered > 0 && (int64_t)covered * 2 >= (int64_t)len) {
						del_ring.push(e.ptr);
					}
					else {
						raw_targets[write_idx++] = e.ptr;
						if (len > 0)
							q.push_back(AcceptedInterval{score, eb, ee});
					}
				}
			}
			continue;
		}

		for (; idx < bucket_end; ++idx) {
			const EntryT& e = sorted[idx];
			const int eb = (int)e.begin;
			const int ee = (int)e.end;
			const int len = ee - eb;
			bool outranked = false;
			if (len > 0) {
				if (min_score <= 0) {
					outranked = hundred_outranks;
				}
				else if (cov.total_covered == 0) {
					outranked = zero_outranks;
				}
				else {
					const int covered = cov.count_covered(eb, ee);
					outranked = is_cover_50
						? ((int64_t)covered * 2 >= (int64_t)len)
						: ((double)covered / len * 100.0 >= query_range_cover);
				}
			}

			if (outranked) {
				del_ring.push(e.ptr);
			}
			else {
				raw_targets[write_idx++] = e.ptr;
				if (len > 0) {
					if (score >= min_score) {
						cov.mark_covered(eb, ee);
						cov.flush();
					}
					else if (push_q) {
						q.push_back(AcceptedInterval{score, eb, ee});
					}
				}
			}
		}
	}

	del_ring.drain();
	return write_idx;
}

}  // namespace

void Pipeline::range_ranking(const int64_t max_target_seqs)
{
	vector<::Target*>& raw_targets = static_cast<vector<::Target*>&>(targets);
	const size_t n = raw_targets.size();
	if (n == 0)
		return;

	const double rr = config.rank_ratio == -1 ? 0.4 : config.rank_ratio;
	const double top_factor = config.toppercent.present() ? (1.0 - config.toppercent / 100.0) : 0.0;
	const double query_range_cover = config.query_range_cover;
	const int qlen = source_query_len;
	const bool use_top = config.toppercent.present() && rr > 0.0 && top_factor > 0.0 && qlen > 0;
	// Guard dense per-base bitmask against chromosome-scale contigs (> 16 Mb)
	// or long contigs (> 256 kb) with very few candidate targets.
	const bool use_bitmask = use_top && qlen <= 16777216 && (qlen <= 262144 || n >= 256);

	RankingScratch& sc = tls_scratch;

	int frame_len[6];
	for (int f = 0; f < 6; ++f)
		frame_len[f] = Frame(f).length(qlen);

	if (use_bitmask && qlen <= 65535 && n <= UINT32_MAX) {
		if (sc.entries16.size() < n)
			sc.entries16.resize(n);
		TargetEntry16* entries16 = sc.entries16.data();
		uint32_t* fhist = sc.fast_hist;

		bool sid_strictly_increasing = true;
		bool fast_hist_ok = true;
		uint32_t prev_sid = 0;
		int32_t min_sc = INT32_MAX;
		int32_t max_sc = INT32_MIN;

		for (size_t i = 0; i < n; ++i) {
			if (i + 16 < n) {
				const char* p = reinterpret_cast<const char*>(raw_targets[i + 16]);
				prefetch_read_nta(p);
				prefetch_read_nta(p + 64);
			}
			Target* t = static_cast<Target*>(raw_targets[i]);
			const int32_t score = t->filter_score;
			const uint32_t sid = t->subject_block_id;
			if (i > 0 && sid <= prev_sid)
				sid_strictly_increasing = false;
			prev_sid = sid;
			if (score < min_sc) min_sc = score;
			if (score > max_sc) max_sc = score;
			if ((uint32_t)score < (uint32_t)RankingScratch::FAST_HIST_SIZE)
				++fhist[score];
			else
				fast_hist_ok = false;

			const unsigned f_idx = t->top_hit.frame_;
			const Frame f = Frame(f_idx);
			const int qpos = (int)t->top_hit.query_pos_;
			const int spos = (int)t->top_hit.subject_pos_;
			const int slen = (int)t->subject.length();
			const int i0 = std::max(qpos - spos, 0);
			const int i1 = std::min(qpos + slen - spos, frame_len[f_idx]);
			const Interval r = TranslatedPosition::absolute_interval(TranslatedPosition(i0, f), TranslatedPosition(i1, f), qlen);
			uint16_t b_pos = 0, e_pos = 0;
			if (r.end_ > r.begin_) {
				const int cb = r.begin_ < 0 ? 0 : r.begin_;
				const int ce = r.end_ > qlen ? qlen : r.end_;
				if (ce > cb) {
					b_pos = (uint16_t)cb;
					e_pos = (uint16_t)ce;
				}
			}
			entries16[i] = TargetEntry16{t, score, b_pos, e_pos};
		}

		const int64_t score_span = (int64_t)max_sc - (int64_t)min_sc;
		if (sid_strictly_increasing && score_span >= 0 && score_span <= 65535 && (size_t)score_span <= n * 4 + 1024) {
			const size_t range = (size_t)score_span + 1;
			if (sc.counts.size() < range + 1)
				sc.counts.resize(range + 1);
			uint32_t* counts = sc.counts.data();

			if (fast_hist_ok) {
				uint32_t sum = 0;
				for (int32_t s = max_sc; s >= min_sc; --s) {
					const size_t b = (size_t)(max_sc - s);
					counts[b] = sum;
					sum += fhist[s];
					fhist[s] = 0;
				}
				counts[range] = sum;
			}
			else {
				const int32_t lo = std::max<int32_t>(0, min_sc);
				const int32_t hi = std::min<int32_t>(RankingScratch::FAST_HIST_SIZE - 1, max_sc);
				for (int32_t s = lo; s <= hi; ++s)
					fhist[s] = 0;
				std::fill(counts, counts + range + 1, 0U);
				for (size_t i = 0; i < n; ++i)
					++counts[(size_t)(max_sc - entries16[i].score) + 1];
				for (size_t b = 1; b <= range; ++b)
					counts[b] += counts[b - 1];
			}

			const int min_possible_threshold = top_min_score(min_sc, rr, top_factor);
			if (min_possible_threshold > max_sc && min_possible_threshold > 0 && !(0.0 >= query_range_cover)) {
				for (size_t i = 0; i < n; ++i) {
					const size_t b = (size_t)(max_sc - entries16[i].score);
					raw_targets[counts[b]++] = entries16[i].ptr;
				}
				sc.trim_if_huge();
				return;
			}

			if (sc.sorted_entries16.size() < n)
				sc.sorted_entries16.resize(n);
			TargetEntry16* sorted = sc.sorted_entries16.data();
			for (size_t i = 0; i < n; ++i) {
				const size_t b = (size_t)(max_sc - entries16[i].score);
				sorted[counts[b]++] = entries16[i];
			}

			const size_t write_idx = run_bucketed_coverage(
				sorted, counts, range, min_sc, max_sc, qlen, rr, top_factor, query_range_cover, sc, raw_targets);
			raw_targets.resize(write_idx);
			sc.trim_if_huge();
			return;
		}

		const int32_t lo = std::max<int32_t>(0, min_sc);
		const int32_t hi = std::min<int32_t>(RankingScratch::FAST_HIST_SIZE - 1, max_sc);
		for (int32_t s = lo; s <= hi; ++s)
			fhist[s] = 0;
	}
	else if (use_bitmask && n <= UINT32_MAX) {
		if (sc.entries32.size() < n)
			sc.entries32.resize(n);
		if (sc.scores32.size() < n)
			sc.scores32.resize(n);
		TargetEntry32* entries32 = sc.entries32.data();
		int32_t* scores32 = sc.scores32.data();
		uint32_t* fhist = sc.fast_hist;

		bool sid_strictly_increasing = true;
		bool fast_hist_ok = true;
		uint32_t prev_sid = 0;
		int32_t min_sc = INT32_MAX;
		int32_t max_sc = INT32_MIN;

		for (size_t i = 0; i < n; ++i) {
			if (i + 16 < n) {
				const char* p = reinterpret_cast<const char*>(raw_targets[i + 16]);
				prefetch_read_nta(p);
				prefetch_read_nta(p + 64);
			}
			Target* t = static_cast<Target*>(raw_targets[i]);
			const int32_t score = t->filter_score;
			const uint32_t sid = t->subject_block_id;
			if (i > 0 && sid <= prev_sid)
				sid_strictly_increasing = false;
			prev_sid = sid;
			if (score < min_sc) min_sc = score;
			if (score > max_sc) max_sc = score;
			if ((uint32_t)score < (uint32_t)RankingScratch::FAST_HIST_SIZE)
				++fhist[score];
			else
				fast_hist_ok = false;

			const unsigned f_idx = t->top_hit.frame_;
			const Frame f = Frame(f_idx);
			const int qpos = (int)t->top_hit.query_pos_;
			const int spos = (int)t->top_hit.subject_pos_;
			const int slen = (int)t->subject.length();
			const int i0 = std::max(qpos - spos, 0);
			const int i1 = std::min(qpos + slen - spos, frame_len[f_idx]);
			const Interval r = TranslatedPosition::absolute_interval(TranslatedPosition(i0, f), TranslatedPosition(i1, f), qlen);
			int32_t b_pos = 0, e_pos = 0;
			if (r.end_ > r.begin_) {
				const int cb = r.begin_ < 0 ? 0 : r.begin_;
				const int ce = r.end_ > qlen ? qlen : r.end_;
				if (ce > cb) {
					b_pos = cb;
					e_pos = ce;
				}
			}
			scores32[i] = score;
			entries32[i] = TargetEntry32{t, b_pos, e_pos};
		}

		const int64_t score_span = (int64_t)max_sc - (int64_t)min_sc;
		if (sid_strictly_increasing && score_span >= 0 && score_span <= 65535 && (size_t)score_span <= n * 4 + 1024) {
			const size_t range = (size_t)score_span + 1;
			if (sc.counts.size() < range + 1)
				sc.counts.resize(range + 1);
			uint32_t* counts = sc.counts.data();

			if (fast_hist_ok) {
				uint32_t sum = 0;
				for (int32_t s = max_sc; s >= min_sc; --s) {
					const size_t b = (size_t)(max_sc - s);
					counts[b] = sum;
					sum += fhist[s];
					fhist[s] = 0;
				}
				counts[range] = sum;
			}
			else {
				const int32_t lo = std::max<int32_t>(0, min_sc);
				const int32_t hi = std::min<int32_t>(RankingScratch::FAST_HIST_SIZE - 1, max_sc);
				for (int32_t s = lo; s <= hi; ++s)
					fhist[s] = 0;
				std::fill(counts, counts + range + 1, 0U);
				for (size_t i = 0; i < n; ++i)
					++counts[(size_t)(max_sc - scores32[i]) + 1];
				for (size_t b = 1; b <= range; ++b)
					counts[b] += counts[b - 1];
			}

			const int min_possible_threshold = top_min_score(min_sc, rr, top_factor);
			if (min_possible_threshold > max_sc && min_possible_threshold > 0 && !(0.0 >= query_range_cover)) {
				for (size_t i = 0; i < n; ++i) {
					const size_t b = (size_t)(max_sc - scores32[i]);
					raw_targets[counts[b]++] = entries32[i].ptr;
				}
				sc.trim_if_huge();
				return;
			}

			if (sc.sorted_entries32.size() < n)
				sc.sorted_entries32.resize(n);
			TargetEntry32* sorted = sc.sorted_entries32.data();
			for (size_t i = 0; i < n; ++i) {
				const size_t b = (size_t)(max_sc - scores32[i]);
				sorted[counts[b]++] = entries32[i];
			}

			const size_t write_idx = run_bucketed_coverage(
				sorted, counts, range, min_sc, max_sc, qlen, rr, top_factor, query_range_cover, sc, raw_targets);
			raw_targets.resize(write_idx);
			sc.trim_if_huge();
			return;
		}

		const int32_t lo = std::max<int32_t>(0, min_sc);
		const int32_t hi = std::min<int32_t>(RankingScratch::FAST_HIST_SIZE - 1, max_sc);
		for (int32_t s = lo; s <= hi; ++s)
			fhist[s] = 0;
	}

	sc.entries.resize(n);
	TargetEntry* entries = sc.entries.data();

	bool sid_strictly_increasing = true;
	uint32_t prev_sid = 0;
	int32_t min_sc = INT32_MAX;
	int32_t max_sc = INT32_MIN;

	for (size_t i = 0; i < n; ++i) {
		if (i + 16 < n) {
			const char* p = reinterpret_cast<const char*>(raw_targets[i + 16]);
			prefetch_read_nta(p);
			prefetch_read_nta(p + 64);
		}
		Target* t = static_cast<Target*>(raw_targets[i]);
		const int32_t score = t->filter_score;
		const uint32_t sid = t->subject_block_id;
		if (i > 0 && sid <= prev_sid)
			sid_strictly_increasing = false;
		prev_sid = sid;
		if (score < min_sc) min_sc = score;
		if (score > max_sc) max_sc = score;
		const unsigned f_idx = t->top_hit.frame_;
		const Frame f = Frame(f_idx);
		const int qpos = (int)t->top_hit.query_pos_;
		const int spos = (int)t->top_hit.subject_pos_;
		const int slen = (int)t->subject.length();
		const int i0 = std::max(qpos - spos, 0);
		const int i1 = std::min(qpos + slen - spos, frame_len[f_idx]);
		const Interval r = TranslatedPosition::absolute_interval(TranslatedPosition(i0, f), TranslatedPosition(i1, f), qlen);
		entries[i] = TargetEntry{t, score, sid, r.begin_, r.end_};
	}

	const TargetEntry* sorted = nullptr;
	const int64_t score_span = (int64_t)max_sc - (int64_t)min_sc;
	if (sid_strictly_increasing && score_span >= 0 && score_span <= 65535 && n <= UINT32_MAX && (size_t)score_span <= n * 4 + 1024) {
		const size_t range = (size_t)score_span + 1;
		sc.counts.assign(range + 1, 0U);
		uint32_t* counts = sc.counts.data();
		for (size_t i = 0; i < n; ++i)
			++counts[(size_t)(max_sc - entries[i].score) + 1];
		for (size_t b = 1; b <= range; ++b)
			counts[b] += counts[b - 1];
		sc.sorted_entries.resize(n);
		TargetEntry* dst = sc.sorted_entries.data();
		for (size_t i = 0; i < n; ++i) {
			const size_t b = (size_t)(max_sc - entries[i].score);
			dst[counts[b]++] = entries[i];
		}
		sorted = dst;
	}
	else {
		std::stable_sort(sc.entries.begin(), sc.entries.end(), [](const TargetEntry& a, const TargetEntry& b) {
			return a.score > b.score || (a.score == b.score && a.subject_block_id < b.subject_block_id);
		});
		sorted = sc.entries.data();
	}

	size_t write_idx = 0;
	DeleteRing del_ring;

	if (use_bitmask) {
		const int min_possible_threshold = top_min_score(sorted[n - 1].score, rr, top_factor);
		const bool is_cover_50 = (query_range_cover == 50.0);

		BitCoverage& cov = sc.cov;
		cov.init(qlen);
		vector<AcceptedInterval>& q = sc.accepted_queue;
		q.clear();
		size_t q_head = 0;

		int32_t last_score = INT32_MIN;
		int min_score = 0;

		for (size_t i = 0; i < n; ++i) {
			const TargetEntry& e = sorted[i];
			if (e.score != last_score) {
				last_score = e.score;
				min_score = top_min_score(e.score, rr, top_factor);
				while (q_head < q.size() && q[q_head].score >= min_score) {
					const int b = std::max(0, q[q_head].begin);
					const int en = std::min(qlen, q[q_head].end);
					cov.mark_covered(b, en);
					++q_head;
				}
				cov.flush();
			}

			const int len = e.end - e.begin;
			bool outranked = false;
			if (len > 0) {
				if (min_score <= 0) {
					outranked = (100.0 >= query_range_cover);
				}
				else if (cov.total_covered == 0) {
					outranked = (0.0 >= query_range_cover);
				}
				else {
					const int b = std::max(0, e.begin);
					const int en = std::min(qlen, e.end);
					const int covered = (en > b) ? cov.count_covered(b, en) : 0;
					outranked = is_cover_50
						? ((int64_t)covered * 2 >= (int64_t)len)
						: ((double)covered / len * 100.0 >= query_range_cover);
				}
			}

			if (outranked) {
				del_ring.push(e.ptr);
			}
			else {
				raw_targets[write_idx++] = e.ptr;
				if (len > 0) {
					if (e.score >= min_score) {
						cov.mark_covered(std::max(0, e.begin), std::min(qlen, e.end));
						cov.flush();
					}
					else if (e.score >= min_possible_threshold) {
						q.push_back(AcceptedInterval{e.score, e.begin, e.end});
					}
				}
			}
		}
	}
	else if (config.toppercent.blank()) {
		IntervalPartition ip(max_target_seqs);
		for (size_t i = 0; i < n; ++i) {
			const TargetEntry& e = sorted[i];
			const int len = e.end - e.begin;
			const int min_score = int((double)e.score / rr);
			const Interval r(e.begin, e.end);
			const bool outranked = (len > 0) && ((double)ip.covered(r, min_score, IntervalPartition::MinScore()) / len * 100.0 >= query_range_cover);
			if (outranked) {
				del_ring.push(e.ptr);
			}
			else {
				raw_targets[write_idx++] = e.ptr;
				ip.insert(r, e.score);
			}
		}
	}
	else {
		IntervalPartition ip(max_target_seqs);
		for (size_t i = 0; i < n; ++i) {
			const TargetEntry& e = sorted[i];
			const int len = e.end - e.begin;
			const int min_score = int((double)e.score / rr / top_factor);
			const Interval r(e.begin, e.end);
			const bool outranked = (len > 0) && ((double)ip.covered(r, min_score, IntervalPartition::MaxScore()) / len * 100.0 >= query_range_cover);
			if (outranked) {
				del_ring.push(e.ptr);
			}
			else {
				raw_targets[write_idx++] = e.ptr;
				ip.insert(r, e.score);
			}
		}
	}

	del_ring.drain();
	raw_targets.resize(write_idx);
	sc.trim_if_huge();
}

Target& Pipeline::target(size_t i)
{
	return (Target&)(this->targets[i]);
}

void Pipeline::run_swipe(bool score_only, Statistics& stat)
{
	vector<DpTarget> vf, vr;
	for (int64_t i = 0; i < n_targets(); ++i)
		target(i).add(*this, vf, vr, (int)i);
	list<Hsp> hsp;
	if (metadata.extension_mode == ::Extension::Mode::REF) {
		hsp = full_3frame_sw(translated_query, FORWARD, vf.begin(), vf.end(), this->dp_stat, score_only, target_parallel);
		hsp.splice(hsp.end(), full_3frame_sw(translated_query, REVERSE, vr.begin(), vr.end(), this->dp_stat, score_only, target_parallel));
	}
	else if (metadata.extension_mode == ::Extension::Mode::REFV) {
		if (!score_only)
			throw std::runtime_error("--ext refv does not support traceback.");
		// The ranges are needed for the range culling or the output, and are final since there is no traceback.
		const bool query_ranges = config.query_range_culling || metadata.output_format->hsp_values != HspValues::NONE;
		hsp = full_3frame_swipe(translated_query, FORWARD, vf.begin(), vf.end(), this->dp_stat, query_ranges, target_parallel);
		hsp.splice(hsp.end(), full_3frame_swipe(translated_query, REVERSE, vr.begin(), vr.end(), this->dp_stat, query_ranges, target_parallel));
	}
	else {
		TaskTimer timer;
		hsp = banded_3frame_swipe(translated_query, FORWARD, vf.begin(), vf.end(), this->dp_stat, score_only, target_parallel);
		hsp.splice(hsp.end(), banded_3frame_swipe(translated_query, REVERSE, vr.begin(), vr.end(), this->dp_stat, score_only, target_parallel));
		if (!target_parallel)
			stat.inc(Statistics::TIME_BANDED_3FRAME_SWIPE, timer.microseconds());
	}
	
	while (!hsp.empty()) {
		list<Hsp> &l = target(hsp.begin()->swipe_target).hsps;
		l.splice(l.end(), hsp, hsp.begin());
	}
}

void build_ranking_worker(PtrVector<::Target>::iterator begin, PtrVector<::Target>::iterator end, atomic<size_t> *next, vector<int32_t> *intervals) {
	PtrVector<::Target>::iterator it;
	while ((it = begin + next->fetch_add(64)) < end) {
		auto e = min(it + 64, end);
		for (; it < e; ++it) {
			(*it)->add_ranges(*intervals);
		}
	}
}

// True if neither the output format nor the HSP filters need anything beyond the score of the
// alignments, so that the full matrix kernel can run without traceback. The vectorized kernel also provides
// the ranges of the alignments without traceback.
static bool score_only_output(const Search::Config& cfg)
{
	const HspValues available = cfg.extension_mode == ::Extension::Mode::REFV ? HspValues::COORDS : HspValues::NONE;
	return full_matrix(cfg.extension_mode)
		&& flag_only(cfg.output_format->hsp_values, available)
		&& ::Extension::filter_hspvalues() == HspValues::NONE;
}

void Pipeline::run(Statistics &stat, const Search::Config& cfg)
{
	TaskTimer timer("Init banded swipe pipeline", target_parallel ? 3 : UINT_MAX);
	Config::set_option(config.padding, 32);
	if (n_targets() == 0)
		return;
	stat.inc(Statistics::TARGET_HITS0, n_targets());

	if (!target_parallel) {
		timer.go("Ungapped stage");
		for (int64_t i = 0; i < n_targets(); ++i)
			target(i).ungapped_stage(*this);
		// Without ranking, all targets are extended and only culled based on their extension scores.
		if (!config.no_ranking) {
			timer.go("Ranking");
			if (!config.query_range_culling)
				rank_targets(config.rank_ratio == -1 ? 0.4 : config.rank_ratio, config.rank_factor == -1.0 ? 1e3 : config.rank_factor, cfg.max_target_seqs);
			else
				range_ranking(cfg.max_target_seqs);
		}
	}
	else {
		timer.finish();
		*log_stream << "Query: " << query_id << "; Seed hits: " << seed_hits.size() << "; Targets: " << n_targets() << endl;
	}

	const bool score_only = score_only_output(cfg), ranking_pass = n_targets() > cfg.max_target_seqs || config.toppercent.present();
	if (ranking_pass) {
		stat.inc(Statistics::TARGET_HITS1, n_targets());
		timer.go("Swipe (score only)");
		run_swipe(true, stat);

		if (target_parallel) {
			timer.go("Building score ranking intervals");
			vector<vector<int32_t>> intervals(config.threads_);
			const size_t interval_count = (source_query_len + ::Target::INTERVAL - 1) / ::Target::INTERVAL;
			for (vector<int32_t> &v : intervals)
				v.resize(interval_count);
			vector<thread> threads;
			atomic<size_t> next(0);
			for (int i = 0; i < config.threads_; ++i)
				threads.emplace_back(build_ranking_worker, targets.begin(), targets.end(), &next, &intervals[i]);
			for (auto &t : threads)
				t.join();

			timer.go("Merging score ranking intervals");
			for (auto it = intervals.begin() + 1; it < intervals.end(); ++it) {
				vector<int32_t>::iterator i = intervals[0].begin(), i1 = intervals[0].end(), j = it->begin();
				for (; i < i1; ++i, ++j)
					*i = max(*i, *j);
			}

			if (config.toppercent.present()) {
				timer.go("Finding outranked targets");
				for (auto i = targets.begin(); i < targets.end(); ++i)
					if ((*i)->is_outranked(intervals[0], 1.0 - config.toppercent / 100)) {
						delete* i;
						*i = nullptr;
					}

				timer.go("Removing outranked targets");
				vector<::Target*>& v(*static_cast<vector<::Target*>*>(&targets));
				auto it = remove_if(v.begin(), v.end(), [](::Target* t) { return t == nullptr; });
				v.erase(it, v.end());
				timer.finish();
			}
			*log_stream << "Targets after score-only ranking: " << targets.size() << endl;
		}
		else {
			timer.go("Score only culling");
			for (int64_t i = 0; i < n_targets(); ++i)
				target(i).set_filter_score();
			score_only_culling(cfg.max_target_seqs);
			stat.inc(Statistics::TIME_SCORE_ONLY_CULLING, timer.microseconds());
		}
	}

	stat.inc(Statistics::TARGET_HITS2, n_targets());
	// The HSPs of a preceding score only pass are final if no traceback is needed.
	if (!score_only || !ranking_pass) {
		timer.go(score_only ? "Swipe (score only)" : "Swipe (traceback)");
		for (int64_t i = 0; i < n_targets(); ++i)
			target(i).reset();
		run_swipe(score_only, stat);
	}

	timer.go("Inner culling");
	for (int64_t i = 0; i < n_targets(); ++i)
		target(i).finish(*this);
	stat.inc(Statistics::TIME_INNER_CULLING, timer.microseconds());
}

}}
