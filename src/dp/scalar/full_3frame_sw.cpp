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
#include <cassert>
#include <cstdint>
#include <list>
#include <stdexcept>
#include <thread>
#include <vector>
#include "../dp.h"

using std::atomic;
using std::list;
using std::max;
using std::min;
using std::runtime_error;
using std::thread;
using std::vector;

namespace {

constexpr uint8_t DIR_MASK = 7;
constexpr uint8_t DIR_DIAG = 0;
constexpr uint8_t DIR_FS_FWD = 1;
constexpr uint8_t DIR_FS_REV = 2;
constexpr uint8_t DIR_HGAP = 3;
constexpr uint8_t DIR_VGAP = 4;
constexpr uint8_t FLAG_HGAP_EXT = 8;
constexpr uint8_t FLAG_VGAP_EXT = 16;

struct Workspace {
	vector<int> prev_col;
	vector<int> cur_col;
	vector<int> hgap;
	vector<uint8_t> dir;
};

static Hsp emit_traceback(
	const Sequence* q,
	Strand strand,
	int dna_len,
	int n_rows,
	const DpTarget& target,
	int best_score,
	double evalue,
	int best_p,
	int best_j,
	const vector<uint8_t>& dir)
{
	Hsp out(true);
	out.swipe_target = target.target_idx;
	out.score = best_score * config.cbs_matrix_scale;
	out.bit_score = score_matrix.bitscore(out.score);
	out.evalue = evalue;
	out.transcript.reserve(size_t(out.score * config.transcript_len_estimate));

	const int gap_open = score_matrix.gap_open();
	const int gap_ext = score_matrix.gap_extend();
	const int fs_pen = score_matrix.frame_shift();

	int i = best_p / 3;
	int f = best_p % 3;
	int j = best_j;
	int rem = best_score;

	out.set_end(i + 1, j + 1, Frame(strand, f), dna_len);

	auto get_dir = [&](int p, int col) -> uint8_t {
		return dir[(size_t)col * (size_t)n_rows + (size_t)p];
	};

	while (rem > 0) {
		const int p = 3 * i + f;
		const uint8_t d = get_dir(p, j) & DIR_MASK;
		if (d == DIR_DIAG) {
			const Letter ql = letter_mask(q[f][i]);
			const Letter sl = letter_mask(target.seq[j]);
			const int m = score_matrix(ql, sl);
			out.push_match(ql, sl, m > 0);
			rem -= m;
			--i;
			--j;
		}
		else if (d == DIR_FS_FWD) {
			const Letter ql = letter_mask(q[f][i]);
			const Letter sl = letter_mask(target.seq[j]);
			const int m = score_matrix(ql, sl);
			out.push_match(ql, sl, m > 0);
			out.transcript.push_back(op_frameshift_forward);
			rem -= m - fs_pen;
			--i;
			--j;
			if (--f < 0) {
				f = 2;
				--i;
			}
		}
		else if (d == DIR_FS_REV) {
			const Letter ql = letter_mask(q[f][i]);
			const Letter sl = letter_mask(target.seq[j]);
			const int m = score_matrix(ql, sl);
			out.push_match(ql, sl, m > 0);
			out.transcript.push_back(op_frameshift_reverse);
			rem -= m - fs_pen;
			--i;
			--j;
			if (++f == 3) {
				f = 0;
				++i;
			}
		}
		else if (d == DIR_HGAP) {
			int len = 1;
			while (get_dir(p, j - len) & FLAG_HGAP_EXT)
				++len;
			out.push_gap(op_deletion, len, target.seq.data() + j);
			rem += gap_open + len * gap_ext;
			j -= len;
		}
		else {
			int len = 1;
			while (get_dir(p - 3 * len, j) & FLAG_VGAP_EXT)
				++len;
			out.push_gap(op_insertion, len, nullptr);
			rem += gap_open + len * gap_ext;
			i -= len;
		}
	}

	if (rem != 0)
		throw runtime_error("Full 3-frame Smith-Waterman traceback score mismatch.");

	out.set_begin(i + 1, j + 1, Frame(strand, f), dna_len);
	out.transcript.reverse();
	out.transcript.push_terminator();
	out.subject_source_range = out.subject_range;
	return out;
}

static bool align_target(
	const Sequence* q,
	const vector<Letter>& q_masked,
	Strand strand,
	int qlen,
	int dna_len,
	const DpTarget& target,
	bool score_only,
	Workspace& ws,
	Hsp& hsp_out)
{
	const int n_rows = (int)q_masked.size();
	const int slen = (int)target.seq.length();
	if (slen <= 0)
		return false;

	const int gap_open = score_matrix.gap_open();
	const int gap_ext = score_matrix.gap_extend();
	const int gap_open_first = gap_open + gap_ext;
	const int fs_pen = score_matrix.frame_shift();

	ws.prev_col.assign((size_t)n_rows + 4, 0);
	ws.cur_col.assign((size_t)n_rows + 4, 0);
	ws.hgap.assign((size_t)n_rows, 0);
	if (!score_only)
		ws.dir.resize((size_t)slen * (size_t)n_rows);

	int best_score = 0;
	int best_p = 0;
	int best_j = 0;

	const Letter* const qm = q_masked.data();

	for (int j = 0; j < slen; ++j) {
		const int* const s_row = score_matrix.row(letter_mask(target.seq[j]));
		const int* const prev = ws.prev_col.data();
		int* const cur = ws.cur_col.data();
		int* const hgap = ws.hgap.data();
		uint8_t* const dir_col = score_only ? nullptr : (ws.dir.data() + (size_t)j * (size_t)n_rows);

		int vgap[3] = { 0, 0, 0 };
		int f = 0;

		if (score_only) {
			for (int p = 0; p < n_rows; ++p) {
				const int m = s_row[qm[p]];
				const int sm4 = prev[p];
				const int sm3 = prev[p + 1];
				const int sm2 = prev[p + 2];

				const int c_diag = sm3 + m;
				const int c_shift = max(sm4, sm2) + (m - fs_pen);
				const int h_in = hgap[p];
				const int v_in = vgap[f];
				const int cell = max(max(0, max(c_diag, c_shift)), max(h_in, v_in));

				const int open = max(0, cell - gap_open_first);
				hgap[p] = max(max(0, h_in - gap_ext), open);
				vgap[f] = max(max(0, v_in - gap_ext), open);
				cur[p + 4] = cell;

				if (cell > best_score) {
					best_score = cell;
					best_p = p;
					best_j = j;
				}

				if (++f == 3)
					f = 0;
			}
		}
		else {
			for (int p = 0; p < n_rows; ++p) {
				const int m = s_row[qm[p]];
				const int sm4 = prev[p];
				const int sm3 = prev[p + 1];
				const int sm2 = prev[p + 2];

				const int c_diag = sm3 + m;
				const int c_fs_fwd = sm4 + (m - fs_pen);
				const int c_fs_rev = sm2 + (m - fs_pen);
				const int h_in = hgap[p];
				const int v_in = vgap[f];

				int cell = 0;
				uint8_t d = 0;
				if (c_diag > cell) {
					cell = c_diag;
					d = DIR_DIAG;
				}
				if (c_fs_fwd > cell) {
					cell = c_fs_fwd;
					d = DIR_FS_FWD;
				}
				if (c_fs_rev > cell) {
					cell = c_fs_rev;
					d = DIR_FS_REV;
				}
				if (h_in > cell) {
					cell = h_in;
					d = DIR_HGAP;
				}
				if (v_in > cell) {
					cell = v_in;
					d = DIR_VGAP;
				}

				const int open = max(0, cell - gap_open_first);
				const int he = max(0, h_in - gap_ext);
				const int ve = max(0, v_in - gap_ext);

				if (he > open) {
					hgap[p] = he;
					d |= FLAG_HGAP_EXT;
				}
				else {
					hgap[p] = open;
				}

				if (ve > open) {
					vgap[f] = ve;
					d |= FLAG_VGAP_EXT;
				}
				else {
					vgap[f] = open;
				}

				cur[p + 4] = cell;
				dir_col[p] = d;

				if (cell > best_score) {
					best_score = cell;
					best_p = p;
					best_j = j;
				}

				if (++f == 3)
					f = 0;
			}
		}

		ws.prev_col.swap(ws.cur_col);
	}

	if (best_score <= 0)
		return false;

	const int score = best_score * config.cbs_matrix_scale;
	const double evalue = score_matrix.evalue(score, qlen, (unsigned)slen);
	if (!score_matrix.report_cutoff(score, evalue))
		return false;

	if (score_only) {
		Hsp h(false);
		h.swipe_target = target.target_idx;
		h.score = score;
		h.bit_score = score_matrix.bitscore(score);
		h.evalue = evalue;
		h.query_range.end_ = min(best_p / 3 + 1, qlen);
		h.query_range.begin_ = max(h.query_range.end_ - (best_j + 1), 0);
		h.frame = strand == FORWARD ? 0 : 3;
		h.query_source_range = TranslatedPosition::absolute_interval(
			TranslatedPosition(h.query_range.begin_, Frame(h.frame)),
			TranslatedPosition(h.query_range.end_, Frame(h.frame)),
			dna_len);
		hsp_out = std::move(h);
	}
	else {
		hsp_out = emit_traceback(q, strand, dna_len, n_rows, target, best_score, evalue, best_p, best_j, ws.dir);
	}
	return true;
}

} // namespace

list<Hsp> full_3frame_sw(
	const TranslatedSequence& query,
	Strand strand,
	vector<DpTarget>::iterator target_begin,
	vector<DpTarget>::iterator target_end,
	DpStat& stat,
	bool score_only,
	bool parallel)
{
	(void)stat;
	list<Hsp> out;
	if (target_begin == target_end)
		return out;

	Sequence q[3];
	query.get_strand(strand, q);
	const int qlen = (int)q[0].length();
	const int dna_len = (int)query.source().length();
	const int n_rows = dna_len - 2;
	if (qlen <= 0 || n_rows <= 0)
		return out;

	assert(n_rows == (int)q[0].length() + (int)q[1].length() + (int)q[2].length());

	vector<Letter> q_masked((size_t)n_rows);
	for (int p = 0; p < n_rows; ++p)
		q_masked[(size_t)p] = letter_mask(q[p % 3][p / 3]);

	const size_t n_targets = (size_t)(target_end - target_begin);
	if (parallel && config.threads_ > 1 && n_targets > 1) {
		const int n_threads = (int)min<size_t>((size_t)config.threads_, n_targets);
		vector<list<Hsp>> thread_out((size_t)n_threads);
		vector<thread> threads;
		threads.reserve((size_t)n_threads);
		atomic<size_t> next(0);
		for (int t = 0; t < n_threads; ++t) {
			threads.emplace_back([&, t]() {
				Workspace ws;
				size_t idx;
				while ((idx = next.fetch_add(1, std::memory_order_relaxed)) < n_targets) {
					Hsp h;
					if (align_target(q, q_masked, strand, qlen, dna_len, target_begin[idx], score_only, ws, h))
						thread_out[(size_t)t].push_back(std::move(h));
				}
			});
		}
		for (auto& th : threads)
			th.join();
		for (auto& l : thread_out)
			out.splice(out.end(), l);
	}
	else {
		Workspace ws;
		for (auto it = target_begin; it != target_end; ++it) {
			Hsp h;
			if (align_target(q, q_masked, strand, qlen, dna_len, *it, score_only, ws, h))
				out.push_back(std::move(h));
		}
	}

	return out;
}
