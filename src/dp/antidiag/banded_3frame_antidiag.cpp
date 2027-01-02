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
#include <climits>
#include <cstdint>
#include <cstring>
#include <iterator>
#include <list>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>
#include "../dp.h"
#include "banded_3frame_antidiag.h"
#include "../swipe/swipe.h"
#include "../swipe/banded_3frame_swipe.h"
#include "util/intrin.h"
#include "util/system.h"
#include "../score_vector_int16.h"
#include "../score_vector_int8.h"
#include "util/simd/transpose16x16.h"

#if defined(__SSE2__) | defined(__ARM_NEON)

using std::list;
using std::pair;
using std::vector;
using std::runtime_error;

namespace DISPATCH_ARCH {

static constexpr int SWIPE_WEIGHT = 4;
struct alignas(16) AntidiagSeam { int16_t s0, s1, s2, h0, h1, h2, p0, p1; };
struct AntidiagStripMeta { int i_base, s_end; size_t dir_off; };
struct AntidiagCluster { int q0, q1, pstride; size_t prof_off; };
struct AntidiagPass1Hit { const Letter* seq; int32_t d_begin, d_end, best_i, best_j; int16_t best_sc; };
struct AntidiagCache {
	const int8_t* mat = nullptr;
	vector<Letter> q_copy[3];
	vector<AntidiagCluster> clusters;
	vector<int8_t> prof_buf;
	size_t prof_used = 0;
	vector<AntidiagPass1Hit> hits;
};
struct AntidiagWorkspace {
	vector<AntidiagSeam> seam;
	vector<int16_t> dir;
	vector<AntidiagStripMeta> strips;
	AntidiagCache cache[2];
	void trim(bool score_only) {
		if (score_only) return;
		if (seam.capacity() > (1u << 18)) vector<AntidiagSeam>().swap(seam);
		if (dir.capacity() > (1u << 23)) vector<int16_t>().swap(dir);
		for (int s = 0; s < 2; ++s) {
			if (cache[s].prof_buf.capacity() > (1u << 24)) {
				vector<int8_t>().swap(cache[s].prof_buf);
				cache[s].clusters.clear();
				cache[s].prof_used = 0;
				cache[s].hits.clear();
				cache[s].mat = nullptr;
			}
		}
	}
};

using Sv = ScoreVector<int16_t, 0>;
static constexpr int CHANNELS = ScoreTraits<Sv>::CHANNELS;
// Number of anti-diagonals that are processed between two transpositions of the profile.
static constexpr int BLOCK = 16;
// Number of target columns that share the same range of anti-diagonals. This determines which cells beyond the band are
// computed, so it is the same for all architectures to get identical results. A strip is processed in sub-strips of
// CHANNELS columns.
static constexpr int STRIP = 16;
static_assert(STRIP % CHANNELS == 0, "Strip width has to be a multiple of the channel count.");

// Traceback bits of a cell, shifted by DIR_BITS * frame.
enum { DIR_GAP = 1, DIR_FRAMESHIFT = 2, DIR_SELECT = 4, DIR_HGAP_EXTEND = 8, DIR_VGAP_EXTEND = 16, DIR_BITS = 5 };

FORCE_INLINE void antidiag_store_seam(AntidiagSeam* dst, Sv s0, Sv s1, Sv s2, Sv h0, Sv h1, Sv h2) {
	store_last_channel({ s0, s1, s2, h0, h1, h2, h1, h2 }, (int16_t*)dst);
}

// Mask of the channels that are located within the query and the strip.
FORCE_INLINE Sv antidiag_lane_mask(int i0, int qlen_f, int strip_w) {
	alignas(32) static const int16_t IDX[16] = { 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15 };
	const Sv idx = Sv::load_aligned(IDX);
	const int hi = std::min(strip_w, std::min(i0 + 1, CHANNELS)), lo = std::max(-1, std::min(i0 - qlen_f, CHANNELS));
	return (Sv(hi) > idx) & (idx > Sv(lo));
}

// Loads the scores of a block of anti-diagonals given the profile pointers of the channels for frame 0. Row k of scores01
// contains the channels of frame 0 followed by those of frame 1, and row k of scores2 the channels of frame 2.
FORCE_INLINE void antidiag_load_scores(const signed char* const* prof, ptrdiff_t pstride, int8_t* scores01, int8_t* scores2) {
#if ARCH_AVX2_KERNELS
	const signed char* p2[CHANNELS];
	for (int u = 0; u < CHANNELS; ++u)
		p2[u] = prof[u] + 2 * pstride;
	transpose_pair(prof, pstride, scores01);
	transpose(p2, CHANNELS, scores2, __m128i());
#else
	const signed char* p01[2 * CHANNELS], *p2[CHANNELS];
	for (int u = 0; u < CHANNELS; ++u) {
		p01[u] = prof[u];
		p01[CHANNELS + u] = prof[u] + pstride;
		p2[u] = prof[u] + 2 * pstride;
	}
#ifdef __ARM_NEON
	transpose(p01, 2 * CHANNELS, scores01, int8x16_t());
#else
	transpose(p01, 2 * CHANNELS, scores01, __m128i());
#endif
	transpose_8x16(p2, scores2);
#endif
}

template<bool Traceback, bool Masked, int Frame>
FORCE_INLINE Sv antidiag_step_frame(Sv sm3, Sv sm4, Sv sm2, Sv m, Sv v_fs, Sv v_open, Sv v_ext, Sv mask, Sv& v, Sv& h, Sv& dir_out)
{
	const Sv fs = max(sm4, sm2) - v_fs;
	const Sv diag = max(sm3, fs) + m;
	const Sv h_in = h, vh = max(v, h_in);
	Sv cur = max(diag, vh);
	if (Masked) cur &= mask;
	const Sv open = sub_floor_zero(cur, v_open), ve = sub_floor_zero(v, v_ext), he = sub_floor_zero(h_in, v_ext);
	if (Traceback) {
		const Sv is_vh = vh > diag;
		// Each comparison mask is -1 where true, so subtracting it appends a 1 bit.
		Sv d = Sv() - (ve > open);
		d = d + d - (he > open);
		d = d + d - blend(sm2 > sm4, v > h_in, is_vh);
		d = d + d - (fs > sm3);
		d = d + d - is_vh;
		dir_out = Frame > 0 ? d << (Frame * DIR_BITS) : d;
	}
	v = max(ve, open);
	h = max(he, open);
	if (Masked) { v &= mask; h &= mask; }
	return cur;
}

// Best scoring cell of a target.
struct AntidiagBest {
	int i, j, f;
	int s;       // anti-diagonal within the strip
	int tie_end; // cells on anti-diagonals before this one also replace the best cell if their score is equal
	int16_t score;
};

// Updates the best cell from the scores of anti-diagonal s given the mask of channels to check. Kept out of line since it is
// rarely called and would otherwise interfere with the register allocation of the main loop.
template<int Frames>
static NO_INLINE void antidiag_update_best(AntidiagBest& best, const int16_t (&scores)[Frames][CHANNELS], uint32_t mask, int i0, int j0, int s) {
	while (mask) {
		const int u = ctz(mask) >> 1;
		mask &= ~(3u << (u * 2));
		for (int f = 0; f < Frames; ++f)
			if (scores[f][u] > best.score || (scores[f][u] == best.score && s < best.tie_end))
				best = { i0 - u, j0 + u, f, s, 0, scores[f][u] };
	}
}

template<bool Traceback, bool Xdrop>
static int antidiag_run_target_impl(const Sequence* q, const int8_t* prof, int pstride, int q0,
	const DpTarget& t, int64_t j_beg, int64_t j_end, int i_max, int16_t init_best, int xdrop,
	AntidiagWorkspace& ws, int& best_i, int& best_j, int& best_f)
{
	const int full_qlen = (int)q[0].length();
	const int qlen = std::min(full_qlen, i_max + 1), qlen2 = std::min((int)q[1].length(), i_max + 1), qlen3 = std::min((int)q[2].length(), i_max + 1);
	AntidiagSeam* seam = nullptr;
	if (j_end - j_beg > CHANNELS) {
		if ((int)ws.seam.size() < full_qlen + 48) ws.seam.resize((size_t)full_qlen + 48);
		seam = ws.seam.data() + 16;
	}
	int prev_w_lo = 0, prev_w_hi = -1;
	// Query position of channel 0 on the first anti-diagonal, and number of anti-diagonals, for the sub-strip starting at j0.
	auto diag_range = [&](int64_t j0) -> pair<int, int> {
		const int offset = (int)((j0 - j_beg) % STRIP);
		const int64_t j_strip = j0 - offset;
		const int sw = (int)std::min<int64_t>(STRIP, j_end - j_strip), i_strip = std::max(0, (int)j_strip + t.d_begin);
		return { i_strip - offset, std::min(qlen - 1, (int)(j_strip + sw - 1) + t.d_end - 1) - i_strip + sw };
	};
	if (Traceback) {
		size_t total_dir = 0;
		ws.strips.clear();
		for (int64_t j0 = j_beg; j0 < j_end; j0 += CHANNELS) {
			const pair<int, int> r = diag_range(j0);
			const int se = std::max(0, r.second);
			ws.strips.push_back({ r.first, se, total_dir });
			total_dir += (size_t)se * CHANNELS;
		}
		if (ws.dir.size() < total_dir) ws.dir.resize(total_dir);
	}
	const Sv v_open(score_matrix.gap_open() + score_matrix.gap_extend());
	const Sv v_ext(score_matrix.gap_extend());
	const Sv v_fs(score_matrix.frame_shift());
	AntidiagBest best{ -1, -1, 0, 0, 0, init_best };
	int xdrop_best = 0;
	bool dropped = false;
	Sv v_best(best.score);
	alignas(32) int8_t scores01[2 * BLOCK * CHANNELS], scores2[BLOCK * CHANNELS];
	const Letter* tseq = t.seq.data();
	size_t strip_idx = 0;
	for (int64_t j0 = j_beg; j0 < j_end; j0 += CHANNELS, ++strip_idx) {
		const int sw = (int)std::min<int64_t>(CHANNELS, j_end - j0);
		const pair<int, int> range = diag_range(j0);
		const int i_base = range.first, s_end = range.second;
		const bool strip_begin = (j0 - j_beg) % STRIP == 0, strip_end = (j0 - j_beg) % STRIP == STRIP - CHANNELS;
		// Of several cells with the best score in a strip, the one on the first anti-diagonal is reported. If the best cell was
		// found in a previous sub-strip, ties on the anti-diagonals before it (s < best.tie_end) therefore replace it.
		if (strip_begin) best.s = 0;
		best.tie_end = best.s;
		v_best = Sv(best.score - int(best.tie_end > 0));
		if (s_end <= 0) {
			prev_w_lo = 0; prev_w_hi = -1;
			if (Xdrop && xdrop_best >= xdrop) break;
			continue;
		}
		if (j0 > j_beg) {
			const int r_lo = i_base - 2, r_hi = i_base + s_end;
			if (prev_w_hi < prev_w_lo) {
				std::fill(seam + r_lo, seam + r_hi + 1, AntidiagSeam{});
			} else {
				if (r_lo < prev_w_lo) std::fill(seam + r_lo, seam + std::min(r_hi, prev_w_lo - 1) + 1, AntidiagSeam{});
				if (r_hi > prev_w_hi) std::fill(seam + std::max(r_lo, prev_w_hi + 1), seam + r_hi + 1, AntidiagSeam{});
			}
		}
		int16_t* dir_base = Traceback ? (ws.dir.data() + ws.strips[strip_idx].dir_off) : nullptr;
		const signed char* base_p[CHANNELS];
		for (int u = 0; u < sw; ++u) {
			const unsigned c = (unsigned)letter_mask(tseq[j0 + u]);
			const int off = (int)(c < AMINO_ACID_COUNT ? c : (unsigned)MASK_LETTER) * 3 * pstride + 32 + (i_base - u - q0);
			base_p[u] = (const signed char*)prof + off;
		}
		Sv strip_max_v;
		int s_done = s_end;
		int cur_xbest = xdrop_best;
		Sv v_xbest(cur_xbest);
		Sv v_xthresh(std::max(0, cur_xbest - xdrop));
		auto run_strip = [&](auto hl_tag, auto hr_tag) {
			constexpr bool HasL = decltype(hl_tag)::value, HasR = decltype(hr_tag)::value;
			Sv v0 = Sv(), v1 = v0, v2 = v0;
			Sv h0 = HasL ? shift_in(Sv(), seam[i_base].h0) : v0, h1 = HasL ? shift_in(Sv(), seam[i_base].h1) : v0, h2 = HasL ? shift_in(Sv(), seam[i_base].h2) : v0;
			Sv d1_0 = HasL ? shift_in(Sv(), seam[i_base].s0) : v0, d1_1 = HasL ? shift_in(Sv(), seam[i_base].s1) : v0, d1_2 = HasL ? shift_in(Sv(), seam[i_base].s2) : v0;
			Sv d2_0 = HasL ? shift_in(Sv(), seam[i_base - 1].s0) : v0, d2_1 = HasL ? shift_in(Sv(), seam[i_base - 1].s1) : v0, d2_2 = HasL ? shift_in(Sv(), seam[i_base - 1].s2) : v0;
			Sv d3_2 = HasL ? shift_in(Sv(), seam[i_base - 2].s2) : v0;
			for (int b = 0; b < s_end; b += BLOCK) {
				const int i_blk = i_base + b, blk_len = std::min(BLOCK, s_end - b);
				// The padding in front of the profile is used as a zero profile for the unused channels of the last strip.
				const signed char* p[CHANNELS];
				for (int u = 0; u < CHANNELS; ++u)
					p[u] = u < sw ? base_p[u] + b : (const signed char*)prof;
				antidiag_load_scores(p, pstride, scores01, scores2);
				Sv blk_max_v;
				auto step_k = [&](auto m_tag, int k)
#if defined(__GNUC__)
					__attribute__((always_inline))
#endif
				{
					constexpr bool M = decltype(m_tag)::value;
					const int i0 = i_blk + k;
					Sv dir0, dir1, dir2;
					const Sv mk0 = M ? antidiag_lane_mask(i0, qlen, sw) : Sv();
					const Sv m0 = Sv::load_expanded(&scores01[2 * k * CHANNELS]);
					const Sv s0 = antidiag_step_frame<Traceback, M, 0>(d2_0, d3_2, d2_1, m0, v_fs, v_open, v_ext, mk0, v0, h0, dir0);
					const Sv mk1 = (!M || i0 < qlen3 || qlen2 == qlen) ? mk0 : antidiag_lane_mask(i0, qlen2, sw);
					const Sv m1 = Sv::load_expanded(&scores01[(2 * k + 1) * CHANNELS]);
					const Sv s1 = antidiag_step_frame<Traceback, M, 1>(d2_1, d2_0, d2_2, m1, v_fs, v_open, v_ext, mk1, v1, h1, dir1);
					d3_2 = d2_2; d2_0 = d1_0;
					const Sv mk2 = (!M || i0 < qlen3 || qlen3 == qlen2) ? mk1 : antidiag_lane_mask(i0, qlen3, sw);
					const Sv m2 = Sv::load_expanded(&scores2[k * CHANNELS]);
					const Sv s2 = antidiag_step_frame<Traceback, M, 2>(d3_2, d2_1, d2_0, m2, v_fs, v_open, v_ext, mk2, v2, h2, dir2);
					if (Traceback) {
						(dir0 | dir1 | dir2).store(dir_base + (size_t)(b + k) * CHANNELS);
					}
					d2_1 = d1_1; d2_2 = d1_2;
					const Sv smax = max(max(s0, s1), s2);
					if (Xdrop) blk_max_v = max(blk_max_v, smax);
					const uint32_t msk = cmpgt_mask(smax, v_best);
					if (UNLIKELY(msk != 0)) {
						if (Traceback) {
							alignas(32) int16_t scores[3][CHANNELS];
							s0.store_aligned(scores[0]); s1.store_aligned(scores[1]); s2.store_aligned(scores[2]);
							antidiag_update_best(best, scores, msk, i0, (int)j0, b + k);
						} else {
							alignas(32) int16_t scores[1][CHANNELS];
							smax.store_aligned(scores[0]);
							antidiag_update_best(best, scores, msk, i0, (int)j0, b + k);
						}
						v_best = Sv(best.score - int(b + k < best.tie_end));
					}
					if (HasR) antidiag_store_seam(&seam[i0 - (CHANNELS - 1)], s0, s1, s2, h0, h1, h2);
					if (HasL) {
						const AntidiagSeam& nx = seam[i0 + 1];
						d1_0 = shift_in(s0, nx.s0); d1_1 = shift_in(s1, nx.s1); d1_2 = shift_in(s2, nx.s2);
						h0 = shift_in(h0, nx.h0); h1 = shift_in(h1, nx.h1); h2 = shift_in(h2, nx.h2);
					} else {
						d1_0 = shift_in(s0, 0); d1_1 = shift_in(s1, 0); d1_2 = shift_in(s2, 0);
						h0 = shift_in(h0, 0); h1 = shift_in(h1, 0); h2 = shift_in(h2, 0);
					}
				};
				if (sw == CHANNELS && blk_len == BLOCK && i_blk >= CHANNELS - 1 && i_blk + BLOCK - 1 < qlen3)
					for (int k = 0; k < BLOCK; ++k) step_k(std::false_type{}, k);
				else
					for (int k = 0; k < blk_len; ++k) step_k(std::true_type{}, k);
				if (STRIP > CHANNELS && best.tie_end > 0 && b + BLOCK >= best.tie_end) {
					best.tie_end = 0;
					v_best = Sv(best.score);
				}
				if (Xdrop) {
					strip_max_v = max(strip_max_v, blk_max_v);
					if (UNLIKELY(cmpgt_mask(blk_max_v, v_xbest) != 0)) {
						cur_xbest = max_entry(blk_max_v).first;
						v_xbest = Sv(cur_xbest);
						v_xthresh = Sv(std::max(0, cur_xbest - xdrop));
					} else if (cur_xbest >= xdrop &&
						i_blk + blk_len - 1 >= prev_w_hi &&
						cmpgt_mask(blk_max_v, v_xthresh) == 0) {
						s_done = b + blk_len;
						break;
					}
				}
			}
		};
		if (j0 > j_beg) { if (j0 + CHANNELS < j_end) run_strip(std::true_type{}, std::true_type{}); else run_strip(std::true_type{}, std::false_type{}); }
		else { if (j0 + CHANNELS < j_end) run_strip(std::false_type{}, std::true_type{}); else run_strip(std::false_type{}, std::false_type{}); }
		prev_w_lo = i_base - (CHANNELS - 1); prev_w_hi = i_base + s_done - CHANNELS;
		if (Traceback && Xdrop) ws.strips[strip_idx].s_end = s_done;
		if (Xdrop) {
			alignas(32) int16_t col_max[CHANNELS];
			strip_max_v.store_aligned(col_max);
			for (int u = 0; u < sw && !dropped; ++u) {
				if (col_max[u] > xdrop_best) xdrop_best = col_max[u];
				else if (xdrop_best - col_max[u] >= xdrop) dropped = true;
			}
			if (dropped && strip_end) break;
		}
	}
	best_i = best.i; best_j = best.j;
	if (Traceback) best_f = best.f;
	return best_i < 0 ? 0 : best.score;
}

template<bool Traceback>
static int antidiag_run_target(const Sequence* q, const int8_t* prof, int pstride, int q0,
	const DpTarget& t, int64_t j_beg, int64_t j_end, int i_max, int16_t init_best, int xdrop,
	AntidiagWorkspace& ws, int& best_i, int& best_j, int& best_f)
{
	return xdrop > 0
		? antidiag_run_target_impl<Traceback, true>(q, prof, pstride, q0, t, j_beg, j_end, i_max, init_best, xdrop, ws, best_i, best_j, best_f)
		: antidiag_run_target_impl<Traceback, false>(q, prof, pstride, q0, t, j_beg, j_end, i_max, init_best, 0, ws, best_i, best_j, best_f);
}

static Hsp antidiag_emit_traceback(const Sequence* q, Strand strand, int dna_len, const DpTarget& target,
	int best_sc, double evalue, int best_i, int best_j, int best_f, int j_beg, const AntidiagWorkspace& ws)
{
	Hsp out(true);
	out.swipe_target = target.target_idx; out.score = best_sc * config.cbs_matrix_scale;
	out.bit_score = score_matrix.bitscore(out.score); out.evalue = evalue;
	out.transcript.reserve(size_t(out.score * config.transcript_len_estimate));
	int i = best_i, j = best_j, f = best_f, rem = best_sc;
	out.set_end(i + 1, j + 1, Frame(strand, f), dna_len);
	const int gap_open = score_matrix.gap_open(), gap_ext = score_matrix.gap_extend(), fs_pen = score_matrix.frame_shift();
	auto get_dir = [&](int r, int c, int fr) -> uint8_t {
		const int m_idx = (c - j_beg) / CHANNELS, u = (c - j_beg) % CHANNELS;
		const AntidiagStripMeta& sm = ws.strips[(size_t)m_idx];
		const int s = r + u - sm.i_base;
		if (UNLIKELY(c < j_beg || (size_t)m_idx >= ws.strips.size() || s < 0 || s >= sm.s_end))
			throw runtime_error("Antidiag traceback bounds.");
		return (uint8_t)((ws.dir[sm.dir_off + (size_t)s * CHANNELS + (size_t)u] >> (fr * DIR_BITS)) & ((1 << DIR_BITS) - 1));
	};
	while (rem > 0) {
		const uint8_t d = get_dir(i, j, f);
		if (!(d & DIR_GAP)) {
			const Letter ql = letter_mask(q[f][i]), sl = letter_mask(target.seq[j]);
			const int m = score_matrix(sl, ql);
			out.push_match(ql, sl, m > 0);
			if (!(d & DIR_FRAMESHIFT)) { rem -= m; --i; --j; }
			else if (!(d & DIR_SELECT)) { out.transcript.push_back(op_frameshift_forward); rem -= m - fs_pen; --i; --j; if (--f < 0) { f = 2; --i; } }
			else { out.transcript.push_back(op_frameshift_reverse); rem -= m - fs_pen; --i; --j; if (++f == 3) { f = 0; ++i; } }
		} else if (!(d & DIR_SELECT)) {
			int len = 1;
			while (get_dir(i, j - len, f) & DIR_HGAP_EXTEND) ++len;
			out.push_gap(op_deletion, len, target.seq.data() + j);
			rem += gap_open + len * gap_ext; j -= len;
		} else {
			int len = 1;
			while (get_dir(i - len, j, f) & DIR_VGAP_EXTEND) ++len;
			out.push_gap(op_insertion, len, nullptr);
			rem += gap_open + len * gap_ext; i -= len;
		}
	}
	if (UNLIKELY(rem != 0)) throw runtime_error("Antidiag traceback score mismatch.");
	out.set_begin(i + 1, j + 1, Frame(strand, f), dna_len);
	out.transcript.reverse();
	out.transcript.push_terminator();
	out.subject_source_range = out.subject_range;
	return out;
}

// Computes the score profile of n query letters, writing the row of letter a to dst + a * stride. May write up to 31
// values past the end of a row.
static void antidiag_build_profile(const Letter* query, int n, int8_t* dst, ptrdiff_t stride) {
#if defined(__SSE4_1__) | defined(__ARM_NEON)
	using Sv8 = ScoreVector<int8_t, 0>;
	static constexpr int N = ScoreTraits<Sv8>::CHANNELS;
	const int full = n - n % N;
	alignas(32) Letter tail[N] = {};
	std::copy(query + full, query + n, tail);
	for (int a = 0; a < AMINO_ACID_COUNT; ++a, dst += stride) {
		const Sv8::Table row(&score_matrix.matrix8()[a << 5]);
		for (int i = 0; i < full; i += N) Sv8(row, query + i).store(dst + i);
		if (full < n) Sv8(row, tail).store(dst + full);
	}
#else
	for (int a = 0; a < AMINO_ACID_COUNT; ++a, dst += stride) {
		const int8_t* row = &score_matrix.matrix8()[a << 5];
		for (int i = 0; i < n; ++i) dst[i] = row[(int)letter_mask(query[i])];
	}
#endif
}

static list<Hsp> banded_3frame_antidiag(const TranslatedSequence& query, Strand strand,
	vector<DpTarget>::iterator target_begin, vector<DpTarget>::iterator target_end, DpStat& stat, bool score_only)
{
	list<Hsp> out;
	if (target_begin == target_end) return out;
	Sequence q[3]; query.get_strand(strand, q);
	const int qlen = (int)q[0].length(), dna_len = (int)query.source().length();
	if (qlen <= 0 || dna_len < 3) return out;
	if (score_matrix.frame_shift() > 16384) {
		vector<DpTarget> ov32;
		return banded_3frame_swipe_targets<int32_t>(target_begin, target_end, score_only, query, strand, stat, false, ov32);
	}
	auto q_span = [&](const DpTarget& t) -> pair<int, int> {
		const int64_t jb = std::max<int64_t>(0, 1 - (int64_t)t.d_end);
		const int64_t je = std::min<int64_t>(t.seq.length(), (int64_t)qlen - t.d_begin);
		if (jb >= je || t.d_end <= t.d_begin) return { qlen, qlen };
		return { std::max(0, (int)jb + t.d_begin - 16), std::min(qlen, (int)je + t.d_end + 16) };
	};
	std::sort(target_begin, target_end, [&](const DpTarget& a, const DpTarget& b) { return q_span(a).first < q_span(b).first; });
	int min_slen = INT_MAX, max_slen = 0;
	for (auto it = target_begin; it < target_end; ++it) {
		const int sl = (int)it->seq.length();
		min_slen = std::min(min_slen, sl);
		max_slen = std::max(max_slen, sl);
	}
	int cutoff_sc = 1;
	if (min_slen <= max_slen) {
		int lo = 1, hi = 4096;
		while (lo < hi) {
			const int mid = (lo + hi) >> 1;
			const int sc_val = mid * config.cbs_matrix_scale;
			if (score_matrix.report_cutoff(sc_val, score_matrix.evalue(sc_val, qlen, (unsigned)min_slen)) ||
				score_matrix.report_cutoff(sc_val, score_matrix.evalue(sc_val, qlen, (unsigned)max_slen)))
				hi = mid;
			else
				lo = mid + 1;
		}
		cutoff_sc = lo;
	}
	const int xdrop = config.raw_swipe_xdrop;
	static thread_local AntidiagWorkspace ws;
	AntidiagCache& sc = ws.cache[strand == REVERSE ? 1 : 0];
	bool cache_hit = (sc.mat == score_matrix.matrix8());
	for (int f = 0; f < 3 && cache_hit; ++f)
		cache_hit = ((Loc)sc.q_copy[f].size() == q[f].length() && std::memcmp(sc.q_copy[f].data(), q[f].data(), (size_t)q[f].length() * sizeof(Letter)) == 0);
	if (!cache_hit) {
		if (sc.prof_buf.capacity() > (1u << 24)) vector<int8_t>().swap(sc.prof_buf);
		sc.mat = score_matrix.matrix8();
		for (int f = 0; f < 3; ++f) sc.q_copy[f].assign(q[f].data(), q[f].data() + q[f].length());
		sc.clusters.clear();
		sc.prof_used = 0;
		sc.hits.clear();
	} else if (score_only) {
		sc.hits.clear();
	}
	auto hit_less = [](const AntidiagPass1Hit& a, const AntidiagPass1Hit& b) {
		if (a.seq != b.seq) return (uintptr_t)a.seq < (uintptr_t)b.seq;
		if (a.d_begin != b.d_begin) return a.d_begin < b.d_begin;
		return a.d_end < b.d_end;
	};
	if (!score_only && sc.hits.size() > 1)
		std::sort(sc.hits.begin(), sc.hits.end(), hit_less);

	vector<DpTarget> ov32;
	for (auto c_beg = target_begin; c_beg < target_end;) {
		pair<int, int> sp = q_span(*c_beg);
		if (sp.first >= sp.second) { ++c_beg; continue; }
		const AntidiagCluster* hit = nullptr;
		for (size_t i = 0; i < sc.clusters.size(); ++i)
			if (sc.clusters[i].q0 <= sp.first && sp.second <= sc.clusters[i].q1) { hit = &sc.clusters[i]; break; }
		int q0 = sp.first, q1 = sp.second, pstride = 0;
		const int8_t* prof_ptr = nullptr;
		auto c_end = c_beg + 1;
		if (hit) {
			q0 = hit->q0; pstride = hit->pstride; prof_ptr = sc.prof_buf.data() + hit->prof_off;
			for (; c_end < target_end; ++c_end) {
				const pair<int, int> nsp = q_span(*c_end);
				if (nsp.first >= nsp.second || nsp.second > hit->q1) break;
			}
		} else {
			for (; c_end < target_end; ++c_end) {
				const pair<int, int> nsp = q_span(*c_end);
				if (nsp.first >= nsp.second || nsp.first > q1 + 256 || (std::max(q1, nsp.second) - q0 > 4096 && nsp.first > q0 + 64)) break;
				q1 = std::max(q1, nsp.second);
			}
			pstride = ((q1 - q0 + 31) & ~31) + 96;
			const size_t prof_off = sc.prof_used, prof_sz = (size_t)AMINO_ACID_COUNT * 3 * (size_t)pstride;
			sc.prof_used += prof_sz;
			if (sc.prof_buf.size() < sc.prof_used) sc.prof_buf.resize(sc.prof_used);
			sc.clusters.push_back({ q0, q1, pstride, prof_off });
			int8_t* cl_prof = sc.prof_buf.data() + prof_off;
			std::memset(cl_prof, 0, prof_sz);
			prof_ptr = cl_prof;
			for (int f = 0; f < 3; ++f) {
				const int qfl = (int)q[f].length(), n = std::max(0, std::min(q1, qfl) - q0);
				antidiag_build_profile(q[f].data() + std::min(q0, qfl), n, cl_prof + f * pstride + 32, 3 * pstride);
			}
		}
		for (auto it = c_beg; it < c_end; ++it) {
			const int64_t jb = std::max<int64_t>(0, 1 - (int64_t)it->d_end);
			const int64_t je = std::min<int64_t>(it->seq.length(), (int64_t)qlen - it->d_begin);
			if (jb >= je || it->d_end <= it->d_begin) continue;
			const unsigned slen = (unsigned)it->seq.length();
			int t_cut = cutoff_sc;
			while (t_cut > 1 && score_matrix.report_cutoff((t_cut - 1) * config.cbs_matrix_scale, score_matrix.evalue((t_cut - 1) * config.cbs_matrix_scale, qlen, slen)))
				--t_cut;
			const int16_t init_best = (int16_t)(t_cut - 1);
			int best_i = 0, best_j = 0, best_f = 0;
			int best_sc = 0;
			if (score_only) {
				best_sc = antidiag_run_target<false>(q, prof_ptr, pstride, q0, *it, jb, je, qlen - 1, init_best, xdrop, ws, best_i, best_j, best_f);
			} else {
				const AntidiagPass1Hit key = { it->seq.data(), it->d_begin, it->d_end, 0, 0, 0 };
				const auto h_it = std::lower_bound(sc.hits.begin(), sc.hits.end(), key, hit_less);
				const AntidiagPass1Hit* h1 = (h_it != sc.hits.end() && h_it->seq == key.seq && h_it->d_begin == key.d_begin && h_it->d_end == key.d_end) ? &(*h_it) : nullptr;
				if (h1) {
					const int64_t je_crop = std::min<int64_t>(je, jb + (((h1->best_j - jb) | (STRIP - 1)) + 1));
					const int i_crop = std::min(qlen - 1, (int)h1->best_i + STRIP - 1);
					best_sc = antidiag_run_target<true>(q, prof_ptr, pstride, q0, *it, jb, je_crop, i_crop, (int16_t)(h1->best_sc - 1), 0, ws, best_i, best_j, best_f);
					if (UNLIKELY(best_sc != h1->best_sc))
						best_sc = antidiag_run_target<true>(q, prof_ptr, pstride, q0, *it, jb, je, qlen - 1, init_best, xdrop, ws, best_i, best_j, best_f);
				} else {
					best_sc = antidiag_run_target<true>(q, prof_ptr, pstride, q0, *it, jb, je, qlen - 1, init_best, xdrop, ws, best_i, best_j, best_f);
				}
			}
			if (UNLIKELY(best_sc >= SHRT_MAX)) {
				out.splice(out.end(), banded_3frame_swipe_targets<int32_t>(it, it + 1, score_only, query, strand, stat, false, ov32));
				continue;
			}
			if (best_sc <= 0) continue;
			const int score = best_sc * config.cbs_matrix_scale;
			const double evalue = score_matrix.evalue(score, qlen, slen);
			if (!score_matrix.report_cutoff(score, evalue)) continue;
			if (score_only) {
				sc.hits.push_back({ it->seq.data(), it->d_begin, it->d_end, best_i, best_j, (int16_t)best_sc });
				Hsp h(false);
				h.swipe_target = it->target_idx; h.score = score; h.bit_score = score_matrix.bitscore(score); h.evalue = evalue;
				h.query_range.end_ = std::min(best_i + 1, qlen);
				h.query_range.begin_ = std::max(h.query_range.end_ - (best_j + 1), 0);
				h.frame = strand == FORWARD ? 0 : 3;
				h.query_source_range = TranslatedPosition::absolute_interval(
					TranslatedPosition(h.query_range.begin_, Frame(h.frame)), TranslatedPosition(h.query_range.end_, Frame(h.frame)), dna_len);
				out.push_back(std::move(h));
			} else {
				out.push_back(antidiag_emit_traceback(q, strand, dna_len, *it, best_sc, evalue, best_i, best_j, best_f, (int)jb, ws));
			}
		}
		c_beg = c_end;
	}
	ws.trim(score_only);
	return out;
}

bool banded_3frame_antidiag_sw(const TranslatedSequence& query, Strand strand,
	vector<DpTarget>::iterator target_begin, vector<DpTarget>::iterator target_end, DpStat& stat, bool score_only, list<Hsp>& out)
{
	if (!score_only) {
		out = banded_3frame_antidiag(query, strand, target_begin, target_end, stat, false);
		return true;
	}
	const ptrdiff_t n_tgt = target_end - target_begin;
	const int qlen = (int)query.index(strand == FORWARD ? 0 : 3).length();
	if (n_tgt <= CHANNELS / 2 || qlen <= 0) {
		out = banded_3frame_antidiag(query, strand, target_begin, target_end, stat, true);
		return true;
	}
	std::stable_sort(target_begin, target_end);
	vector<DpTarget> anti_targets;
	auto swipe_end = target_begin;
	for (auto g = target_begin; g < target_end;) {
		const int m = (int)std::min<ptrdiff_t>(CHANNELS, target_end - g);
		int band = 0, i1 = INT_MAX, q_lo = qlen, q_hi = 0;
		int64_t w_anti = 0;
		for (int k = 0; k < m; ++k) {
			const DpTarget& t = g[k];
			const int b = t.d_end - t.d_begin;
			band = std::max(band, b);
			i1 = std::min(i1, std::max(t.d_end - 1, 0));
			const int64_t jb = std::max<int64_t>(0, 1 - (int64_t)t.d_end);
			const int64_t je = std::min<int64_t>(t.seq.length(), (int64_t)qlen - t.d_begin);
			if (jb < je && b > 0) {
				w_anti += ((je - jb + CHANNELS - 1) / CHANNELS) * std::min(qlen, b + STRIP - 1);
				q_lo = std::min(q_lo, std::max(0, (int)jb + t.d_begin - 16));
				q_hi = std::max(q_hi, std::min(qlen, (int)je + t.d_end + 16));
			}
		}
		int max_span = 0;
		for (int k = 0; k < m; ++k)
			max_span = std::max(max_span, (int)g[k].seq.length() - (i1 - (g[k].d_end - 1)));
		const int j_cols = std::max(0, std::min(max_span, qlen - (i1 + 1 - band)));
		const int64_t w_swipe = (int64_t)j_cols * std::min(qlen, band);
		if (q_hi > q_lo) w_anti += (int64_t)(q_hi - q_lo) * 32 / CHANNELS;
		if (m > CHANNELS / 2 && w_swipe * SWIPE_WEIGHT <= w_anti * 8) {
			if (swipe_end != g) std::move(g, g + m, swipe_end);
			swipe_end += m;
		} else {
			if (anti_targets.empty()) anti_targets.reserve((size_t)(target_end - g));
			anti_targets.insert(anti_targets.end(), std::make_move_iterator(g), std::make_move_iterator(g + m));
		}
		g += m;
	}
	if (swipe_end == target_begin) {
		out = banded_3frame_antidiag(query, strand, anti_targets.begin(), anti_targets.end(), stat, true);
		return true;
	}
	if (anti_targets.empty())
		return false;
	vector<DpTarget> ov16, ov32;
	out = banded_3frame_swipe_targets<ScoreVector<int16_t, SHRT_MIN>>(target_begin, swipe_end, true, query, strand, stat, false, ov16);
	if (!ov16.empty())
		out.splice(out.end(), banded_3frame_swipe_targets<int32_t>(ov16.begin(), ov16.end(), true, query, strand, stat, false, ov32));
	out.splice(out.end(), banded_3frame_antidiag(query, strand, anti_targets.begin(), anti_targets.end(), stat, true));
	return true;
}

}

#endif
