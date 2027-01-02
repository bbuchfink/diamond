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

#pragma once

#include <list>
#include <vector>
#include "../dp.h"
#include "util/simd.h"

namespace DISPATCH_ARCH {

#if defined(__SSE2__) | defined(__ARM_NEON)
// Distributes the targets over the anti-diagonal and the standard kernel. Returns true if all targets were
// processed, with the results stored in out. Returns false if all targets should be computed by the standard kernel
// instead, in which case out is left empty and the target range has been sorted.
bool banded_3frame_antidiag_sw(const TranslatedSequence& query,
	Strand strand,
	std::vector<DpTarget>::iterator target_begin,
	std::vector<DpTarget>::iterator target_end,
	DpStat& stat,
	bool score_only,
	std::list<Hsp>& out);
#endif

}
