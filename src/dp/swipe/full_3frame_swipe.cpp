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

// Vectorized version of full_3frame_sw (dp/scalar/full_3frame_sw.cpp) without traceback, using the
// inter-sequence approach of SWIPE (Rognes 2011): each channel of a score vector holds a different target, all
// targets are aligned against the same query column by column, and a channel is reloaded with the next target as
// soon as its current one is finished. The results are identical to those of the scalar implementation.
// Optionally, the exact ranges of the reported alignments are computed by a second pass on the reversed sequences.

#include <algorithm>
#include <climits>
#include <cstdint>
#include <list>
#include <stdexcept>
#include <vector>
#include "../dp.h"
#include "swipe.h"
#include "util/memory/alignment.h"
#include "util/simd/dispatch.h"
#include "util/simd/transpose.h"
#include "../score_vector_int16.h"
#include "../score_vector_int8.h"

using std::list;
using std::max;
using std::min;
using std::runtime_error;
using std::vector;

namespace DISPATCH_ARCH { namespace Full3Frame {

struct Query {
	Strand strand;
	int len, dna_len;
	// Letters of the three frames interleaved, i.e. ordered by their position on the strand.
	vector<Letter> letters;
};

#if defined(__SSE2__) | defined(__ARM_NEON)

// Number of query rows after which the running column maximum is saved. Has to be a multiple of 3.
constexpr int BLOCK_SIZE = 96;

template<typename Sv>
struct Cell {
	Sv score, hgap;
};

template<typename Sv>
using AlignedVector = vector<Sv, Util::Memory::AlignmentAllocator<Sv, 32>>;

template<typename Sv>
struct Penalties {
	Penalties() :
		gap_open(score_matrix.gap_open() + score_matrix.gap_extend()),
		gap_extend(score_matrix.gap_extend()),
		frame_shift(score_matrix.frame_shift())
	{}
	const Sv gap_open, gap_extend, frame_shift;
};

/* Computes one cell. sm1 to sm4 are the scores of the previous column 1 to 4 rows above the current one.

   Scores are offset such that 0 is the lowest value of the score type, so the saturating arithmetic clips at 0
   like the scalar code does. The frame shift penalty is subtracted before adding the match score, which keeps both
   operands within the range of the score type. If that subtraction is clipped, the cell can only get the match
   score itself, which it also gets at least from the diagonal. */
template<bool RESET, typename Sv>
FORCE_INLINE void update_cell(Cell<Sv>& cell, const Sv& match, const Penalties<Sv>& pen, const Sv& reset_mask,
	Sv& sm1, Sv& sm2, Sv& sm3, Sv& sm4, Sv& vgap, Sv& best)
{
	Sv prev = cell.score, hgap = cell.hgap;
	if (RESET) {
		prev = blend(prev, Sv(), reset_mask);
		hgap = blend(hgap, Sv(), reset_mask);
	}
	Sv score = max(sm3, max(sm4, sm2) - pen.frame_shift) + match;
	score = max(score, max(hgap, vgap));
	best = max(best, score);
	const Sv open = score - pen.gap_open;
	cell.score = score;
	cell.hgap = max(hgap - pen.gap_extend, open);
	vgap = max(vgap - pen.gap_extend, open);
	sm4 = sm3;
	sm3 = sm2;
	sm2 = sm1;
	sm1 = prev;
}

// Computes one column, updating the cells of the previous column in place. If RESET is set, the previous column is
// taken as zero for the channels in reset_mask. block_best receives the running column maximum after each block.
template<bool RESET, typename Sv>
Sv update_column(Cell<Sv>* cells, const Letter* query, const int rows, const SwipeProfile<Sv>& profile,
	const Penalties<Sv>& penalties, const Sv reset_mask, Sv* block_best)
{
	const Penalties<Sv> pen(penalties);
	Sv sm1, sm2, sm3, sm4, vgap0, vgap1, vgap2, best;
	for (int begin = 0; begin < rows; begin += BLOCK_SIZE) {
		const int end = min(begin + BLOCK_SIZE, rows);
		int p = begin;
		for (; p + 3 <= end; p += 3) {
			update_cell<RESET>(cells[p], profile.get(query[p]), pen, reset_mask, sm1, sm2, sm3, sm4, vgap0, best);
			update_cell<RESET>(cells[p + 1], profile.get(query[p + 1]), pen, reset_mask, sm1, sm2, sm3, sm4, vgap1, best);
			update_cell<RESET>(cells[p + 2], profile.get(query[p + 2]), pen, reset_mask, sm1, sm2, sm3, sm4, vgap2, best);
		}
		if (p < end)
			update_cell<RESET>(cells[p], profile.get(query[p]), pen, reset_mask, sm1, sm2, sm3, sm4, vgap0, best);
		if (p + 1 < end)
			update_cell<RESET>(cells[p + 1], profile.get(query[p + 1]), pen, reset_mask, sm1, sm2, sm3, sm4, vgap1, best);
		*block_best++ = best;
	}
	return best;
}

template<typename Sv>
typename ScoreTraits<Sv>::Score channel_score(const Sv& v, int channel)
{
	return reinterpret_cast<const typename ScoreTraits<Sv>::Score*>(&v)[channel];
}

// Returns the first row of the column that has the given score, which has to be the maximum of the column.
template<typename Sv>
int find_row(const Cell<Sv>* cells, const Sv* block_best, int channel, typename ScoreTraits<Sv>::Score score)
{
	int block = 0;
	while (channel_score(block_best[block], channel) != score)
		++block;
	int p = block * BLOCK_SIZE;
	while (channel_score(cells[p].score, channel) != score)
		++p;
	return p;
}

/* Computation of the query ranges. The score pass yields the score and the end cell of an alignment, its begin is
   found by aligning the reversed sequences starting from the end cell, until the score is reached again. This is only
   done for the reported alignments and leaves the score pass unaffected.

   Each channel has its own origin on the query, so that row 0 is the end of the alignment for all of them. Only
   alignments starting at the origin are of interest: scores are offset by a bias above the lowest value of the score
   type, and only the origin has a score of zero, while all other cells of the matrix boundary have the lowest value.
   A cell whose score is not positive cannot be part of an optimal alignment (the remaining part of the alignment would
   score at least as high and end before the end cell, but the score pass reports the first end cell in the order of
   the columns and rows). This permits to restrict the computation to the blocks of rows that have positive scores. */

// Alignment found by the score pass whose begin has yet to be computed.
struct EndPoint {
	const DpTarget* target;
	Hsp* hsp;
	int score, p, j;
};

// Scores of the target letters along the reversed query, computed on demand.
struct ReversedProfile {
	enum { PADDING = 32 };
	ReversedProfile(const Query& query) :
		query(query)
	{}
	const int8_t* get(const Letter target_letter) {
		const int l = (int)letter_mask(target_letter);
		vector<int8_t>& v = scores[l];
		if (v.empty()) {
			const int8_t* row = &score_matrix.matrix8()[l << 5];
			v.reserve(query.letters.size() + PADDING);
			for (auto i = query.letters.crbegin(); i != query.letters.crend(); ++i)
				v.push_back(row[(int)*i]);
			v.insert(v.end(), PADDING, SCHAR_MIN);
		}
		return v.data();
	}
	const Query& query;
	vector<int8_t> scores[32];
};

template<typename Sv>
struct ReversedColumn {
	Sv sm1, sm2, sm3, sm4, vgap0, vgap1, vgap2;
};

template<typename Sv>
FORCE_INLINE Sv load_scores(const int8_t* scores, const ScoreVector<int16_t, SHRT_MIN>&) {
	return Sv::load_expanded(scores);
}

#if defined(__SSE4_1__) | defined(__ARM_NEON)
template<typename Sv>
FORCE_INLINE Sv load_scores(const int8_t* scores, const ScoreVector<int8_t, SCHAR_MIN>&) {
	return Sv(scores);
}
#endif

// Number of sequences transposed at once, which has to divide the block size.
template<typename Sv>
constexpr int transpose_width() {
	return ScoreTraits<Sv>::CHANNELS > 16 ? 32 : 16;
}

template<int WIDTH>
FORCE_INLINE void transpose_scores(const int8_t** in, int8_t* out) {
#if ARCH_AVX2_KERNELS
	if (WIDTH == 32) {
		transpose(in, 32, out, __m256i());
		return;
	}
#endif
#ifdef __ARM_NEON
	transpose(in, 16, out, int8x16_t());
#else
	transpose(in, 16, out, __m128i());
#endif
}

// Computes one block of rows of a column of the reversed matrix and returns the maximum score.
template<typename Sv>
Sv update_reversed_block(Cell<Sv>* cells, const int8_t* scores, const Penalties<Sv>& penalties, ReversedColumn<Sv>& column)
{
	constexpr int WIDTH = transpose_width<Sv>();
	const Penalties<Sv> pen(penalties);
	const Sv no_reset;
	ReversedColumn<Sv> c(column);
	Sv best;
	for (int p = 0; p < BLOCK_SIZE; p += 3, scores += 3 * WIDTH) {
		update_cell<false>(cells[p], load_scores<Sv>(scores, Sv()), pen, no_reset, c.sm1, c.sm2, c.sm3, c.sm4, c.vgap0, best);
		update_cell<false>(cells[p + 1], load_scores<Sv>(scores + WIDTH, Sv()), pen, no_reset, c.sm1, c.sm2, c.sm3, c.sm4, c.vgap1, best);
		update_cell<false>(cells[p + 2], load_scores<Sv>(scores + 2 * WIDTH, Sv()), pen, no_reset, c.sm1, c.sm2, c.sm3, c.sm4, c.vgap2, best);
	}
	column = c;
	return best;
}

// Computes the begin of up to CHANNELS alignments.
template<typename Sv>
void find_begin(const Query& query, ReversedProfile& profile, const EndPoint* end_points, const int count,
	const Penalties<Sv>& penalties, AlignedVector<Cell<Sv>>& cells)
{
	using Score = typename ScoreTraits<Sv>::Score;
	constexpr int CHANNELS = ScoreTraits<Sv>::CHANNELS, WIDTH = transpose_width<Sv>();
	static_assert(BLOCK_SIZE % WIDTH == 0 && BLOCK_SIZE % 3 == 0, "Invalid block size");

	const int rows = (int)query.letters.size();
	int8_t blank[32];
	std::fill(blank, blank + 32, (int8_t)SCHAR_MIN);

	int max_score = 0, max_p = 0;
	for (int i = 0; i < count; ++i) {
		max_score = max(max_score, end_points[i].score);
		max_p = max(max_p, end_points[i].p);
	}
	const int bias = ScoreTraits<Sv>::max_int_score() - 1 - max_score;
	const Score origin = Score(ScoreTraits<Sv>::zero_score() + bias);
	const int block_count = max_p / BLOCK_SIZE + 1;
	if (cells.size() < size_t(block_count) * BLOCK_SIZE)
		cells.resize(size_t(block_count) * BLOCK_SIZE);

	// Cells that do not exceed the threshold are not extended, which are all cells for the finished channels.
	Score threshold_[CHANNELS];
	std::fill(threshold_, threshold_ + CHANNELS, ScoreTraits<Sv>::max_score());
	std::fill(threshold_, threshold_ + count, origin);
	Sv threshold = load_sv<Sv>(threshold_);
	const uint32_t all_equal = cmp_mask(threshold, threshold);
	const auto positive = [&threshold, all_equal](const Sv& v) {
		return cmp_mask(max(v, threshold), threshold) != all_equal;
	};

	std::fill(cells.begin(), cells.begin() + BLOCK_SIZE, Cell<Sv>());
	int block_begin = 0, block_end = 1, active = count;
	alignas(32) int8_t scores[BLOCK_SIZE * WIDTH];

	for (int col = 0; active > 0; ++col) {
		if (block_begin >= block_end)
			throw runtime_error("Full 3-frame Smith-Waterman failed to compute the query range.");
		const int8_t* channel_scores[WIDTH];
		int offset[WIDTH];
		for (int i = 0; i < WIDTH; ++i) {
			const bool good = i < count && threshold_[i] == origin && col <= end_points[i].j;
			channel_scores[i] = good ? profile.get(end_points[i].target->seq[end_points[i].j - col]) : nullptr;
			offset[i] = good ? rows - 1 - end_points[i].p : 0;
		}

		ReversedColumn<Sv> column;
		if (col == 0)
			column.sm3 = Sv(origin);
		Sv col_best;
		int next_begin = block_count, next_end = 0;
		for (int block = block_begin; block < block_count; ++block) {
			Cell<Sv>* const block_cells = &cells[size_t(block) * BLOCK_SIZE];
			if (block >= block_end) {
				if (!positive(max(max(max(column.sm1, column.sm2), max(column.sm3, column.sm4)), max(column.vgap0, max(column.vgap1, column.vgap2)))))
					break;
				std::fill(block_cells, block_cells + BLOCK_SIZE, Cell<Sv>());
			}
			for (int k = 0; k < BLOCK_SIZE; k += WIDTH) {
				const int8_t* in[WIDTH];
				for (int i = 0; i < WIDTH; ++i) {
					const int pos = offset[i] + block * BLOCK_SIZE + k;
					in[i] = channel_scores[i] && pos < rows ? channel_scores[i] + pos : blank;
				}
				transpose_scores<WIDTH>(in, scores + k * WIDTH);
			}
			const Sv best = update_reversed_block(block_cells, scores, penalties, column);
			col_best = max(col_best, best);
			// The gap scores of a block cannot exceed its best score.
			if (positive(best)) {
				next_begin = min(next_begin, block);
				next_end = block + 1;
			}
		}

		Score col_best_[CHANNELS];
		store_sv(col_best, col_best_);
		bool finished = false;
		for (int i = 0; i < count; ++i) {
			const EndPoint& e = end_points[i];
			const Score score = Score(origin + e.score);
			if (threshold_[i] != origin || col_best_[i] != score)
				continue;
			int p = block_begin * BLOCK_SIZE;
			while (channel_score(cells[p].score, i) != score)
				++p;
			const int begin = e.p - p;
			e.hsp->set_begin(begin / 3, e.j - col, Frame(query.strand, begin % 3), query.dna_len);
			e.hsp->subject_source_range = e.hsp->subject_range;
			threshold_[i] = ScoreTraits<Sv>::max_score();
			finished = true;
			--active;
		}
		if (finished)
			threshold = load_sv<Sv>(threshold_);
		block_begin = next_begin;
		block_end = next_end;
	}
}

template<typename Sv>
void find_begin(const Query& query, ReversedProfile& profile, vector<EndPoint>::const_iterator begin, vector<EndPoint>::const_iterator end)
{
	const Penalties<Sv> penalties;
	AlignedVector<Cell<Sv>> cells;
	for (auto i = begin; i < end;) {
		const int n = (int)min(end - i, (ptrdiff_t)ScoreTraits<Sv>::CHANNELS);
		find_begin<Sv>(query, profile, &*i, n, penalties, cells);
		i += n;
	}
}

static void compute_ranges(const Query& query, vector<EndPoint>& end_points, const int max_penalty)
{
	if (end_points.empty())
		return;
	// Alignments of similar score have a similar extent, so the channels finish at about the same time.
	std::stable_sort(end_points.begin(), end_points.end(), [](const EndPoint& a, const EndPoint& b) { return a.score > b.score; });
	ReversedProfile profile(query);
	auto it = end_points.cbegin();
	const auto end = end_points.cend();
#if defined(__SSE4_1__) | defined(__ARM_NEON)
	// Leaves enough of the 8 bit range for the bias to suppress alignments not starting at the origin.
	constexpr int MAX_SCORE_8BIT = 200;
	if (max_penalty <= SCHAR_MAX) {
		it = std::partition_point(it, end, [](const EndPoint& e) { return e.score > MAX_SCORE_8BIT; });
		if (end - it <= ScoreTraits<ScoreVector<int16_t, SHRT_MIN>>::CHANNELS)
			it = end;
		find_begin<ScoreVector<int8_t, SCHAR_MIN>>(query, profile, it, end);
	}
	else
		it = end;
#else
	it = end;
#endif
	find_begin<ScoreVector<int16_t, SHRT_MIN>>(query, profile, end_points.cbegin(), it);
}

// If end_points is given, the exact end of the alignment is set and the alignment is added to it to have its begin
// computed. Otherwise, the ranges are only estimated from the end cell.
static void add_hsp(const Query& query, const DpTarget& target, int raw_score, int best_p, int best_j, list<Hsp>& out, vector<EndPoint>* end_points)
{
	if (raw_score <= 0)
		return;
	const int score = raw_score * config.cbs_matrix_scale;
	const double evalue = score_matrix.evalue(score, query.len, (unsigned)target.seq.length());
	if (!score_matrix.report_cutoff(score, evalue))
		return;
	out.emplace_back(false);
	Hsp& h = out.back();
	h.swipe_target = target.target_idx;
	h.score = score;
	h.bit_score = score_matrix.bitscore(score);
	h.evalue = evalue;
	if (end_points) {
		h.set_end(best_p / 3 + 1, best_j + 1, Frame(query.strand, best_p % 3), query.dna_len);
		end_points->push_back({ &target, &h, raw_score, best_p, best_j });
		return;
	}
	h.query_range.end_ = min(best_p / 3 + 1, query.len);
	h.query_range.begin_ = max(h.query_range.end_ - (best_j + 1), 0);
	h.frame = query.strand == FORWARD ? 0 : 3;
	h.query_source_range = TranslatedPosition::absolute_interval(
		TranslatedPosition(h.query_range.begin_, Frame(h.frame)),
		TranslatedPosition(h.query_range.end_, Frame(h.frame)),
		query.dna_len);
}

// Aligns the targets and returns those whose score exceeds the range of the score type.
template<typename Sv>
vector<const DpTarget*> align_targets(const Query& query, const vector<const DpTarget*>& targets, list<Hsp>& out, vector<EndPoint>* end_points)
{
	using Score = typename ScoreTraits<Sv>::Score;
	constexpr int CHANNELS = ScoreTraits<Sv>::CHANNELS;
	static const int8_t BLANK[32] = {};

	struct Channel {
		const DpTarget* target;
		int pos, best_p, best_j;
		Score best;
	};

	vector<const DpTarget*> overflow;
	if (targets.empty())
		return overflow;

	const int rows = (int)query.letters.size();
	const Penalties<Sv> penalties;
	AlignedVector<Cell<Sv>> cells(rows, Cell<Sv>());
	AlignedVector<Sv> block_best((rows + BLOCK_SIZE - 1) / BLOCK_SIZE, Sv());
	SwipeProfile<Sv> profile;

	Channel channels[CHANNELS];
	size_t next = 0;
	int active = 0;
	const auto load_target = [&](Channel& c) {
		c.target = next < targets.size() ? targets[next++] : nullptr;
		c.pos = c.best_p = c.best_j = 0;
		c.best = ScoreTraits<Sv>::zero_score();
		return c.target != nullptr;
	};
	for (Channel& c : channels)
		if (load_target(c))
			++active;

	Score reset_mask[CHANNELS] = {};
	bool reset = false;

	while (active > 0) {
		// This is rebuilt for each column since computing the profile may modify it.
		const int8_t* target_scores[32];
		std::fill(target_scores, target_scores + 32, BLANK);
		for (int i = 0; i < CHANNELS; ++i)
			if (channels[i].target)
				target_scores[i] = &score_matrix.matrix8()[(int)letter_mask(channels[i].target->seq[channels[i].pos]) << 5];
		profile.set(target_scores);

		const Sv col_best = reset
			? update_column<true>(cells.data(), query.letters.data(), rows, profile, penalties, load_sv<Sv>(reset_mask), block_best.data())
			: update_column<false>(cells.data(), query.letters.data(), rows, profile, penalties, Sv(), block_best.data());
		if (reset) {
			std::fill(reset_mask, reset_mask + CHANNELS, (Score)0);
			reset = false;
		}

		Score col_best_[CHANNELS];
		store_sv(col_best, col_best_);
		for (int i = 0; i < CHANNELS; ++i) {
			Channel& c = channels[i];
			if (!c.target)
				continue;
			if (col_best_[i] == ScoreTraits<Sv>::max_score())
				overflow.push_back(c.target);
			else {
				if (col_best_[i] > c.best) {
					c.best = col_best_[i];
					c.best_p = find_row(cells.data(), block_best.data(), i, c.best);
					c.best_j = c.pos;
				}
				if (++c.pos < (int)c.target->seq.length())
					continue;
				add_hsp(query, *c.target, ScoreTraits<Sv>::int_score(c.best), c.best_p, c.best_j, out, end_points);
			}
			if (load_target(c)) {
				reset_mask[i] = (Score)-1;
				reset = true;
			}
			else
				--active;
		}
	}
	return overflow;
}

#endif

}

list<Hsp> full_3frame_swipe(const TranslatedSequence& query, Strand strand, vector<DpTarget>::iterator target_begin,
	vector<DpTarget>::iterator target_end, DpStat& stat, bool query_ranges, bool parallel)
{
	if (parallel)
		throw runtime_error("Parallel execution is not supported in full_3frame_swipe.");
#if defined(__SSE2__) | defined(__ARM_NEON)
	list<Hsp> out;
	Full3Frame::Query q;
	Sequence frames[3];
	query.get_strand(strand, frames);
	q.strand = strand;
	q.len = (int)frames[0].length();
	q.dna_len = (int)query.source().length();
	const int rows = q.dna_len - 2;
	if (target_begin == target_end || q.len <= 0 || rows <= 0)
		return out;
	q.letters.reserve(rows);
	for (int p = 0; p < rows; ++p)
		q.letters.push_back(letter_mask(frames[p % 3][p / 3]));

	vector<const DpTarget*> targets;
	targets.reserve(target_end - target_begin);
	for (auto it = target_begin; it != target_end; ++it)
		if (it->seq.length() > 0)
			targets.push_back(&*it);
	// Longest targets first, to not have few of them left occupying the channels at the end.
	std::stable_sort(targets.begin(), targets.end(), [](const DpTarget* a, const DpTarget* b) { return a->seq.length() > b->seq.length(); });

	// The vectorized code uses the 8 bit score matrix, which cannot represent any user defined stop match score.
	const int max_penalty = max(score_matrix.gap_open() + score_matrix.gap_extend(), score_matrix.frame_shift()),
		stop_index = STOP_LETTER * 32 + STOP_LETTER;
	vector<Full3Frame::EndPoint> end_points;
	vector<Full3Frame::EndPoint>* const end_points_ptr = query_ranges ? &end_points : nullptr;
	if (score_matrix.matrix8()[stop_index] == score_matrix.matrix32()[stop_index]) {
#if defined(__SSE4_1__) | defined(__ARM_NEON)
		// If all targets fit into the 16 bit channels, using 8 bit channels saves no work.
		if (max_penalty <= SCHAR_MAX && targets.size() > ScoreTraits<ScoreVector<int16_t, SHRT_MIN>>::CHANNELS)
			targets = Full3Frame::align_targets<ScoreVector<int8_t, SCHAR_MIN>>(q, targets, out, end_points_ptr);
#endif
		if (max_penalty <= SHRT_MAX)
			targets = Full3Frame::align_targets<ScoreVector<int16_t, SHRT_MIN>>(q, targets, out, end_points_ptr);
		Full3Frame::compute_ranges(q, end_points, max_penalty);
	}

	if (!targets.empty()) {
		vector<DpTarget> remaining;
		remaining.reserve(targets.size());
		for (const DpTarget* t : targets)
			remaining.push_back(*t);
		// The scalar code obtains the ranges from the traceback.
		out.splice(out.end(), ::full_3frame_sw(query, strand, remaining.begin(), remaining.end(), stat, !query_ranges, false));
	}
	return out;
#else
	return ::full_3frame_sw(query, strand, target_begin, target_end, stat, !query_ranges, false);
#endif
}

}

DISPATCH_7(std::list<Hsp>, full_3frame_swipe, const TranslatedSequence&, query, Strand, strand, std::vector<DpTarget>::iterator, target_begin, std::vector<DpTarget>::iterator, target_end, DpStat&, stat, bool, query_ranges, bool, parallel)
