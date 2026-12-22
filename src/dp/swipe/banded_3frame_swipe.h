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

// Defined in banded_3frame_swipe.cpp, explicitly instantiated there for int32_t and ScoreVector<int16_t, SHRT_MIN>.
template<typename Sv>
std::list<Hsp> banded_3frame_swipe_targets(std::vector<DpTarget>::const_iterator begin,
	std::vector<DpTarget>::const_iterator end,
	bool score_only,
	const TranslatedSequence& query,
	Strand strand,
	DpStat& stat,
	bool parallel,
	std::vector<DpTarget>& overflow);

}
