// -*- C++ -*-

#include "BeamRunCondition.hh"

#include <cmath>
#include <unordered_map>
#include <unordered_set>

#include "DatabasePDG.hh"
#include "UserParamMan.hh"

#include <spdlog/spdlog.h>

namespace
{

struct BeamRunRange {
  UInt_t first_run_num;
  UInt_t last_run_num;
  BeamSpecies particle;
  Double_t momentum_gev_c;  // positive magnitude [GeV/c]; always set
  Int_t charge;             // ±1; required for every table row
};

// Beam condition per run, from the run summaries. Each entry covers consecutive runs with the
// same particle, momentum, and charge; runs absent from the table (dummy, junk, clock, beam tune,
// no beam, runs without a known particle, ...) have no entry, i.e. no beam condition unless
// UserParam gives one.
// Ordered by run_num; the section comments give the beam momentum of the entries below them.
const BeamRunRange kBeamRunRanges[] = {
  // --- 0.735 GeV/c ---
  {1916, 1933, BeamSpecies::Pion, 0.735, -1},
  {1934, 1947, BeamSpecies::Kaon, 0.735, -1},
  {1971, 2051, BeamSpecies::Kaon, 0.735, -1},
  {2053, 2057, BeamSpecies::Kaon, 0.735, -1},

  // --- 1.144 GeV/c ---
  {2058, 2062, BeamSpecies::Pion, 1.144, -1},

  // --- 0.645 GeV/c ---
  {2105, 2121, BeamSpecies::Kaon, 0.645, -1},
  {2123, 2123, BeamSpecies::Kaon, 0.645, -1},
  {2125, 2125, BeamSpecies::Kaon, 0.645, -1},
  {2127, 2132, BeamSpecies::Kaon, 0.645, -1},
  {2134, 2140, BeamSpecies::Kaon, 0.645, -1},
  {2142, 2143, BeamSpecies::Kaon, 0.645, -1},

  // --- 0.735 GeV/c ---
  {2144, 2147, BeamSpecies::Kaon, 0.735, -1},
  {2150, 2150, BeamSpecies::Kaon, 0.735, -1},
  {2153, 2168, BeamSpecies::Kaon, 0.735, -1},
  {2170, 2171, BeamSpecies::Kaon, 0.735, -1},
  {2173, 2174, BeamSpecies::Kaon, 0.735, -1},
  {2177, 2180, BeamSpecies::Kaon, 0.735, -1},
  {2208, 2213, BeamSpecies::Kaon, 0.735, -1},
  {2215, 2216, BeamSpecies::Kaon, 0.735, -1},
  {2260, 2260, BeamSpecies::Kaon, 0.735, -1},
  {2263, 2264, BeamSpecies::Kaon, 0.735, -1},
  {2266, 2272, BeamSpecies::Kaon, 0.735, -1},
  {2274, 2287, BeamSpecies::Kaon, 0.735, -1},
  {2290, 2300, BeamSpecies::Kaon, 0.735, -1},
  {2304, 2306, BeamSpecies::Kaon, 0.735, -1},
  {2309, 2309, BeamSpecies::Kaon, 0.735, -1},
  {2311, 2318, BeamSpecies::Kaon, 0.735, -1},
  {2321, 2324, BeamSpecies::Kaon, 0.735, -1},
  {2327, 2327, BeamSpecies::Kaon, 0.735, -1},
  {2329, 2329, BeamSpecies::Kaon, 0.735, -1},
  {2331, 2331, BeamSpecies::Kaon, 0.735, -1},
  {2333, 2333, BeamSpecies::Kaon, 0.735, -1},
  {2336, 2337, BeamSpecies::Kaon, 0.735, -1},
  {2339, 2339, BeamSpecies::Kaon, 0.735, -1},
  {2341, 2341, BeamSpecies::Kaon, 0.735, -1},
  {2343, 2344, BeamSpecies::Kaon, 0.735, -1},
  {2346, 2347, BeamSpecies::Kaon, 0.735, -1},
  {2349, 2349, BeamSpecies::Kaon, 0.735, -1},
  {2351, 2352, BeamSpecies::Kaon, 0.735, -1},
  {2354, 2357, BeamSpecies::Kaon, 0.735, -1},
  {2359, 2366, BeamSpecies::Kaon, 0.735, -1},
  {2368, 2370, BeamSpecies::Kaon, 0.735, -1},
  {2372, 2374, BeamSpecies::Kaon, 0.735, -1},
  {2376, 2380, BeamSpecies::Kaon, 0.735, -1},
  {2382, 2393, BeamSpecies::Kaon, 0.735, -1},
  {2395, 2395, BeamSpecies::Kaon, 0.735, -1},
  {2408, 2421, BeamSpecies::Kaon, 0.735, -1},
  {2423, 2428, BeamSpecies::Kaon, 0.735, -1},
  {2431, 2432, BeamSpecies::Kaon, 0.735, -1},
  {2434, 2443, BeamSpecies::Kaon, 0.735, -1},
  {2447, 2454, BeamSpecies::Kaon, 0.735, -1},
  {2456, 2460, BeamSpecies::Kaon, 0.735, -1},
  {2462, 2463, BeamSpecies::Kaon, 0.735, -1},
  {2465, 2466, BeamSpecies::Kaon, 0.735, -1},
  {2468, 2471, BeamSpecies::Kaon, 0.735, -1},
  {2485, 2487, BeamSpecies::Kaon, 0.735, -1},

  // --- 1.000 GeV/c ---
  {2489, 2489, BeamSpecies::Pion, 1.000, -1},
  {2491, 2492, BeamSpecies::Proton, 1.000, -1},

  // --- 0.814 GeV/c ---
  {2494, 2494, BeamSpecies::Proton, 0.814, -1},
  {2496, 2498, BeamSpecies::Proton, 0.814, -1},
  {2500, 2500, BeamSpecies::Kaon, 0.814, -1},
  {2502, 2502, BeamSpecies::Pion, 0.814, -1},

  // --- 0.645 GeV/c ---
  {2504, 2504, BeamSpecies::Proton, 0.645, -1},
  {2506, 2506, BeamSpecies::Kaon, 0.645, -1},
  {2508, 2509, BeamSpecies::Pion, 0.645, -1},

  // --- 0.400 GeV/c ---
  {2511, 2512, BeamSpecies::Pion, 0.400, -1},

  // --- 0.300 GeV/c ---
  {2514, 2514, BeamSpecies::Pion, 0.300, -1},

  // --- 1.000 GeV/c ---
  {2516, 2516, BeamSpecies::Pion, 1.000, +1},
  {2518, 2518, BeamSpecies::Proton, 1.000, +1},

  // --- 0.814 GeV/c ---
  {2520, 2520, BeamSpecies::Pion, 0.814, +1},
  {2522, 2522, BeamSpecies::Proton, 0.814, +1},

  // --- 0.645 GeV/c ---
  {2524, 2524, BeamSpecies::Pion, 0.645, +1},
  {2527, 2527, BeamSpecies::Proton, 0.645, +1},

  // --- 0.400 GeV/c ---
  {2529, 2529, BeamSpecies::Pion, 0.400, +1},
  {2531, 2531, BeamSpecies::Proton, 0.400, +1},
  {2534, 2535, BeamSpecies::Pion, 0.400, +1},

  // --- 0.300 GeV/c ---
  {2537, 2537, BeamSpecies::Pion, 0.300, +1},
  {2542, 2542, BeamSpecies::Pion, 0.300, +1},
  {2544, 2544, BeamSpecies::Proton, 0.300, +1},
  {2546, 2546, BeamSpecies::Proton, 0.300, +1},

  // --- 0.735 GeV/c ---
  {2560, 2562, BeamSpecies::Pion, 0.735, -1},
  {2568, 2570, BeamSpecies::Pion, 0.735, -1},
  {2580, 2581, BeamSpecies::Proton, 0.735, -1},

  // --- 0.933 GeV/c ---
  {2585, 2585, BeamSpecies::Proton, 0.933, -1},

  // --- 0.755 GeV/c ---
  {2587, 2587, BeamSpecies::Proton, 0.755, -1},

  // --- 0.715 GeV/c ---
  {2589, 2590, BeamSpecies::Proton, 0.715, -1},

  // --- 0.645 GeV/c ---
  {2592, 2592, BeamSpecies::Proton, 0.645, -1},

  // --- 1.000 GeV/c ---
  {2594, 2596, BeamSpecies::Pion, 1.000, -1},
  {2599, 2599, BeamSpecies::Pion, 1.000, -1},
  {2601, 2604, BeamSpecies::Pion, 1.000, -1},
  {2606, 2607, BeamSpecies::Pion, 1.000, -1},

  // --- 0.715 GeV/c ---
  {2609, 2612, BeamSpecies::Kaon, 0.715, -1},
  {2615, 2616, BeamSpecies::Kaon, 0.715, -1},
  {2618, 2619, BeamSpecies::Kaon, 0.715, -1},
  {2622, 2636, BeamSpecies::Kaon, 0.715, -1},
  {2647, 2648, BeamSpecies::Kaon, 0.715, -1},
  {2650, 2653, BeamSpecies::Kaon, 0.715, -1},
  {2655, 2655, BeamSpecies::Kaon, 0.715, -1},
  {2680, 2680, BeamSpecies::Kaon, 0.715, -1},
  {2682, 2684, BeamSpecies::Kaon, 0.715, -1},
  {2686, 2687, BeamSpecies::Kaon, 0.715, -1},
  {2689, 2693, BeamSpecies::Kaon, 0.715, -1},
  {2695, 2695, BeamSpecies::Kaon, 0.715, -1},
  {2697, 2697, BeamSpecies::Kaon, 0.715, -1},
  {2699, 2700, BeamSpecies::Kaon, 0.715, -1},
  {2702, 2706, BeamSpecies::Kaon, 0.715, -1},

  // --- 0.755 GeV/c ---
  {2708, 2711, BeamSpecies::Kaon, 0.755, -1},
  {2713, 2713, BeamSpecies::Kaon, 0.755, -1},
  {2715, 2715, BeamSpecies::Kaon, 0.755, -1},
  {2718, 2719, BeamSpecies::Kaon, 0.755, -1},
  {2721, 2726, BeamSpecies::Kaon, 0.755, -1},
  {2729, 2729, BeamSpecies::Kaon, 0.755, -1},
  {2731, 2732, BeamSpecies::Kaon, 0.755, -1},
  {2734, 2736, BeamSpecies::Kaon, 0.755, -1},
  {2738, 2739, BeamSpecies::Kaon, 0.755, -1},
  {2741, 2742, BeamSpecies::Kaon, 0.755, -1},
  {2747, 2755, BeamSpecies::Kaon, 0.755, -1},
  {2757, 2757, BeamSpecies::Kaon, 0.755, -1},
  {2759, 2764, BeamSpecies::Kaon, 0.755, -1},
  {2767, 2772, BeamSpecies::Kaon, 0.755, -1},

  // --- 0.715 GeV/c ---
  {2774, 2785, BeamSpecies::Kaon, 0.715, -1},
  {2787, 2788, BeamSpecies::Kaon, 0.715, -1},
  {2790, 2794, BeamSpecies::Kaon, 0.715, -1},
  {2796, 2797, BeamSpecies::Kaon, 0.715, -1},

  // --- 0.790 GeV/c ---
  {2799, 2800, BeamSpecies::Kaon, 0.790, -1},
  {2803, 2806, BeamSpecies::Kaon, 0.790, -1},
  {2815, 2818, BeamSpecies::Kaon, 0.790, -1},
  {2820, 2820, BeamSpecies::Kaon, 0.790, -1},
  {2822, 2828, BeamSpecies::Kaon, 0.790, -1},
  {2833, 2834, BeamSpecies::Kaon, 0.790, -1},
  {2836, 2837, BeamSpecies::Kaon, 0.790, -1},
  {2841, 2842, BeamSpecies::Kaon, 0.790, -1},
  {2844, 2844, BeamSpecies::Kaon, 0.790, -1},

  // --- 0.600 GeV/c ---
  {2846, 2848, BeamSpecies::Kaon, 0.600, -1},

  // --- 0.933 GeV/c ---
  {2851, 2851, BeamSpecies::Pion, 0.933, -1},
  {2853, 2854, BeamSpecies::Pion, 0.933, -1},
  {2856, 2861, BeamSpecies::Kaon, 0.933, -1},
  {2863, 2868, BeamSpecies::Kaon, 0.933, -1},
  {2870, 2875, BeamSpecies::Kaon, 0.933, -1},

  // --- 0.685 GeV/c ---
  {2883, 2884, BeamSpecies::Kaon, 0.685, -1},
  {2887, 2889, BeamSpecies::Kaon, 0.685, -1},
  {2891, 2896, BeamSpecies::Kaon, 0.685, -1},
  {2898, 2898, BeamSpecies::Kaon, 0.685, -1},
  {2901, 2901, BeamSpecies::Kaon, 0.685, -1},
  {2903, 2906, BeamSpecies::Kaon, 0.685, -1},
  {2909, 2910, BeamSpecies::Kaon, 0.685, -1},

  // --- 0.814 GeV/c ---
  {2912, 2914, BeamSpecies::Kaon, 0.814, -1},
  {2916, 2918, BeamSpecies::Kaon, 0.814, -1},
  {2921, 2924, BeamSpecies::Kaon, 0.814, -1},
  {2926, 2928, BeamSpecies::Kaon, 0.814, -1},
  {2930, 2935, BeamSpecies::Kaon, 0.814, -1},

  // --- 0.842 GeV/c ---
  {2939, 2940, BeamSpecies::Kaon, 0.842, -1},
  {2942, 2943, BeamSpecies::Kaon, 0.842, -1},

  // --- 0.645 GeV/c ---
  {2977, 2979, BeamSpecies::Kaon, 0.645, -1},
  {2981, 2981, BeamSpecies::Kaon, 0.645, -1},
  {2983, 2983, BeamSpecies::Kaon, 0.645, -1},
  {2985, 2990, BeamSpecies::Kaon, 0.645, -1},

  // --- 0.870 GeV/c ---
  {2992, 2993, BeamSpecies::Kaon, 0.870, -1},
  {2995, 2997, BeamSpecies::Kaon, 0.870, -1},
  {2999, 3000, BeamSpecies::Kaon, 0.870, -1},

  // --- 0.665 GeV/c ---
  {3005, 3010, BeamSpecies::Kaon, 0.665, -1},
  {3012, 3012, BeamSpecies::Kaon, 0.665, -1},
  {3014, 3014, BeamSpecies::Kaon, 0.665, -1},
  {3016, 3016, BeamSpecies::Kaon, 0.665, -1},
  {3018, 3019, BeamSpecies::Kaon, 0.665, -1},
  {3021, 3021, BeamSpecies::Kaon, 0.665, -1},
  {3023, 3023, BeamSpecies::Kaon, 0.665, -1},
  {3025, 3025, BeamSpecies::Kaon, 0.665, -1},
  {3027, 3027, BeamSpecies::Kaon, 0.665, -1},

  // --- 0.842 GeV/c ---
  {3030, 3032, BeamSpecies::Kaon, 0.842, -1},
  {3034, 3036, BeamSpecies::Kaon, 0.842, -1},
  {3038, 3038, BeamSpecies::Kaon, 0.842, -1},
  {3040, 3040, BeamSpecies::Kaon, 0.842, -1},
  {3042, 3043, BeamSpecies::Kaon, 0.842, -1},

  // --- 0.735 GeV/c ---
  {3642, 3644, BeamSpecies::Kaon, 0.735, -1},
  {3646, 3648, BeamSpecies::Kaon, 0.735, -1},

  // --- 0.964 GeV/c ---
  {3650, 3652, BeamSpecies::Pion, 0.964, -1},
  {3654, 3666, BeamSpecies::Pion, 0.964, -1},
  {3668, 3669, BeamSpecies::Pion, 0.964, -1},

  // --- 1.144 GeV/c ---
  {3688, 3703, BeamSpecies::Proton, 1.144, -1},

  // --- 0.964 GeV/c ---
  {3704, 3712, BeamSpecies::Proton, 0.964, -1},
  {3730, 3737, BeamSpecies::Pion, 0.964, +1},
  {3739, 3742, BeamSpecies::Pion, 0.964, +1},

  // --- 1.144 GeV/c ---
  {3743, 3749, BeamSpecies::Pion, 1.144, +1},

  // --- 0.735 GeV/c ---
  {3750, 3759, BeamSpecies::Pion, 0.735, -1},
  {3761, 3761, BeamSpecies::Pion, 0.735, -1},
  {3762, 3779, BeamSpecies::Kaon, 0.735, -1},
  {3781, 3781, BeamSpecies::Kaon, 0.735, -1},

  // --- 0.902 GeV/c ---
  {3782, 3782, BeamSpecies::Kaon, 0.902, -1},
  {3784, 3784, BeamSpecies::Kaon, 0.902, -1},

  // --- 0.685 GeV/c ---
  {3813, 3813, BeamSpecies::Kaon, 0.685, -1},

  // --- 0.902 GeV/c ---
  {3830, 3844, BeamSpecies::Kaon, 0.902, -1},
  {3846, 3847, BeamSpecies::Kaon, 0.902, -1},

  // --- 0.933 GeV/c ---
  {3848, 3853, BeamSpecies::Kaon, 0.933, -1},
  {3855, 3855, BeamSpecies::Kaon, 0.933, -1},
  {3857, 3861, BeamSpecies::Kaon, 0.933, -1},
  {3863, 3867, BeamSpecies::Kaon, 0.933, -1},

  // --- 0.814 GeV/c ---
  {3868, 3876, BeamSpecies::Kaon, 0.814, -1},

  // --- 0.735 GeV/c ---
  {4292, 4301, BeamSpecies::Kaon, 0.735, -1},
  // --- pi- 0.735 GeV/c ---
  {4306, 4309, BeamSpecies::Pion, 0.735, -1},
  {4312, 4312, BeamSpecies::Pion, 0.735, -1},
  // --- 0.735 GeV/c ---
  {4315, 4315, BeamSpecies::Kaon, 0.735, -1},
  {4317, 4317, BeamSpecies::Kaon, 0.735, -1},
  {4323, 4323, BeamSpecies::Kaon, 0.735, -1},
  {4325, 4325, BeamSpecies::Kaon, 0.735, -1},
  {4327, 4328, BeamSpecies::Kaon, 0.735, -1},
  // --- pbar 1.144 GeV/c ---
  {4330, 4330, BeamSpecies::Proton, 1.144, -1},
  {4332, 4333, BeamSpecies::Proton, 1.144, -1},
  {4336, 4336, BeamSpecies::Proton, 1.144, -1},
  {4338, 4338, BeamSpecies::Proton, 1.144, -1},
  {4340, 4340, BeamSpecies::Proton, 1.144, -1},
  {4342, 4342, BeamSpecies::Proton, 1.144, -1},
  {4344, 4344, BeamSpecies::Proton, 1.144, -1},
  // --- pi- 1.055 GeV/c ---
  {4348, 4351, BeamSpecies::Pion, 1.055, -1},
  // --- 0.735 GeV/c ---
  {4359, 4362, BeamSpecies::Kaon, 0.735, -1},
  // --- pi+ 1.055 GeV/c ---
  {4367, 4369, BeamSpecies::Pion, 1.055, +1},
  // --- 0.715 GeV/c ---
  {4385, 4385, BeamSpecies::Kaon, 0.715, -1},
  {4387, 4388, BeamSpecies::Kaon, 0.715, -1},
  {4392, 4393, BeamSpecies::Kaon, 0.715, -1},
  {4395, 4395, BeamSpecies::Kaon, 0.715, -1},
  {4397, 4397, BeamSpecies::Kaon, 0.715, -1},
  {4399, 4400, BeamSpecies::Kaon, 0.715, -1},
  // --- 0.755 GeV/c ---
  {4406, 4410, BeamSpecies::Kaon, 0.755, -1},
  // --- 0.735 GeV/c ---
  {4413, 4417, BeamSpecies::Kaon, 0.735, -1},
  {4419, 4422, BeamSpecies::Kaon, 0.735, -1},
  {4424, 4424, BeamSpecies::Kaon, 0.735, -1},
  {4426, 4429, BeamSpecies::Kaon, 0.735, -1},
  // --- 0.870 GeV/c ---
  {4437, 4437, BeamSpecies::Kaon, 0.870, -1},
  {4442, 4451, BeamSpecies::Kaon, 0.870, -1},
  // --- 0.735 GeV/c ---
  {4456, 4458, BeamSpecies::Kaon, 0.735, -1},
  {4460, 4462, BeamSpecies::Kaon, 0.735, -1},
  // --- 0.685 GeV/c ---
  {4468, 4470, BeamSpecies::Kaon, 0.685, -1},
  {4472, 4478, BeamSpecies::Kaon, 0.685, -1},
  {4480, 4485, BeamSpecies::Kaon, 0.685, -1},
  {4487, 4488, BeamSpecies::Kaon, 0.685, -1},
  {4490, 4492, BeamSpecies::Kaon, 0.685, -1},
  // --- 0.645 GeV/c ---
  {4494, 4502, BeamSpecies::Kaon, 0.645, -1},
  {4504, 4504, BeamSpecies::Kaon, 0.645, -1},
  {4506, 4506, BeamSpecies::Kaon, 0.645, -1},
  {4508, 4510, BeamSpecies::Kaon, 0.645, -1},
  {4523, 4526, BeamSpecies::Kaon, 0.645, -1},
  {4528, 4528, BeamSpecies::Kaon, 0.645, -1},
  {4530, 4533, BeamSpecies::Kaon, 0.645, -1},
  // --- 0.814 GeV/c ---
  {4536, 4538, BeamSpecies::Kaon, 0.814, -1},
  {4542, 4543, BeamSpecies::Kaon, 0.814, -1},
  {4545, 4545, BeamSpecies::Kaon, 0.814, -1},
  {4547, 4547, BeamSpecies::Kaon, 0.814, -1},
  {4549, 4550, BeamSpecies::Kaon, 0.814, -1},
  {4552, 4554, BeamSpecies::Kaon, 0.814, -1},
  {4556, 4556, BeamSpecies::Kaon, 0.814, -1},
  {4558, 4559, BeamSpecies::Kaon, 0.814, -1},
  {4561, 4561, BeamSpecies::Kaon, 0.814, -1},
  // --- 0.842 GeV/c ---
  {4564, 4566, BeamSpecies::Kaon, 0.842, -1},
  {4568, 4568, BeamSpecies::Kaon, 0.842, -1},
  {4570, 4570, BeamSpecies::Kaon, 0.842, -1},
  {4572, 4574, BeamSpecies::Kaon, 0.842, -1},
  {4576, 4576, BeamSpecies::Kaon, 0.842, -1},
  // --- 0.735 GeV/c ---
  {4579, 4582, BeamSpecies::Kaon, 0.735, -1},
  {4584, 4584, BeamSpecies::Kaon, 0.735, -1},
  {4586, 4587, BeamSpecies::Kaon, 0.735, -1},
  // --- pbar 1.144 GeV/c ---
  {4591, 4595, BeamSpecies::Proton, 1.144, -1},
  {4598, 4599, BeamSpecies::Proton, 1.144, -1},
  {4601, 4607, BeamSpecies::Proton, 1.144, -1},
  {4609, 4611, BeamSpecies::Proton, 1.144, -1},
  {4613, 4620, BeamSpecies::Proton, 1.144, -1},
  // --- pbar 1.170 GeV/c ---
  {4625, 4627, BeamSpecies::Proton, 1.170, -1},
  {4629, 4638, BeamSpecies::Proton, 1.170, -1},
  {4641, 4646, BeamSpecies::Proton, 1.170, -1},
  // --- pbar 1.114 GeV/c ---
  {4649, 4655, BeamSpecies::Proton, 1.114, -1},
  {4658, 4659, BeamSpecies::Proton, 1.114, -1},
  {4661, 4667, BeamSpecies::Proton, 1.114, -1},
  {4669, 4671, BeamSpecies::Proton, 1.114, -1},
  // --- pbar 1.055 GeV/c ---
  {4674, 4678, BeamSpecies::Proton, 1.055, -1},
  {4680, 4681, BeamSpecies::Proton, 1.055, -1},
  {4683, 4686, BeamSpecies::Proton, 1.055, -1},
  {4689, 4691, BeamSpecies::Proton, 1.055, -1},
  {4693, 4693, BeamSpecies::Proton, 1.055, -1},
  {4695, 4696, BeamSpecies::Proton, 1.055, -1},
  // --- pbar 1.000 GeV/c ---
  {4699, 4700, BeamSpecies::Proton, 1.000, -1},
  {4702, 4706, BeamSpecies::Proton, 1.000, -1},
  {4718, 4725, BeamSpecies::Proton, 1.000, -1},
  {4727, 4730, BeamSpecies::Proton, 1.000, -1},
  // --- pbar 0.933 GeV/c ---
  {4733, 4736, BeamSpecies::Proton, 0.933, -1},
  {4738, 4739, BeamSpecies::Proton, 0.933, -1},
  {4741, 4744, BeamSpecies::Proton, 0.933, -1},
  {4746, 4749, BeamSpecies::Proton, 0.933, -1},
  // --- pi- 1.037 GeV/c ---
  {4754, 4756, BeamSpecies::Pion, 1.037, -1},
  {4758, 4764, BeamSpecies::Pion, 1.037, -1},
  {4766, 4766, BeamSpecies::Pion, 1.037, -1},
  {4768, 4768, BeamSpecies::Pion, 1.037, -1},
  // --- pi- 1.000 GeV/c ---
  {4770, 4772, BeamSpecies::Pion, 1.000, -1},
  {4774, 4778, BeamSpecies::Pion, 1.000, -1},
  {4780, 4781, BeamSpecies::Pion, 1.000, -1},
  // --- pi- 0.966 GeV/c ---
  {4783, 4784, BeamSpecies::Pion, 0.966, -1},
  {4786, 4795, BeamSpecies::Pion, 0.966, -1},
  // --- pi- 1.073 GeV/c ---
  {4798, 4806, BeamSpecies::Pion, 1.073, -1},
  // --- pi- 1.109 GeV/c ---
  {4809, 4816, BeamSpecies::Pion, 1.109, -1},
  {4818, 4818, BeamSpecies::Pion, 1.109, -1},
  // --- pbar 1.170 GeV/c ---
  {4822, 4829, BeamSpecies::Proton, 1.170, -1},
  {4831, 4831, BeamSpecies::Proton, 1.170, -1},
  {4833, 4835, BeamSpecies::Proton, 1.170, -1},
  {4837, 4840, BeamSpecies::Proton, 1.170, -1},
  {4842, 4844, BeamSpecies::Proton, 1.170, -1},
  {4846, 4852, BeamSpecies::Proton, 1.170, -1},
  {4854, 4857, BeamSpecies::Proton, 1.170, -1},
  {4860, 4864, BeamSpecies::Proton, 1.170, -1},
  // --- pbar 1.144 GeV/c ---
  {4867, 4875, BeamSpecies::Proton, 1.144, -1},
  {4877, 4879, BeamSpecies::Proton, 1.144, -1},
  {4881, 4894, BeamSpecies::Proton, 1.144, -1},
  {4896, 4900, BeamSpecies::Proton, 1.144, -1},
  // --- pbar 1.114 GeV/c ---
  {4903, 4904, BeamSpecies::Proton, 1.114, -1},
  {4906, 4906, BeamSpecies::Proton, 1.114, -1},
  {4908, 4909, BeamSpecies::Proton, 1.114, -1},
  {4912, 4916, BeamSpecies::Proton, 1.114, -1},
  {4918, 4918, BeamSpecies::Proton, 1.114, -1},
  {4920, 4932, BeamSpecies::Proton, 1.114, -1},
  {4934, 4940, BeamSpecies::Proton, 1.114, -1},
  // --- pbar 1.055 GeV/c ---
  {4943, 4945, BeamSpecies::Proton, 1.055, -1},
  {4947, 4948, BeamSpecies::Proton, 1.055, -1},
  {4950, 4952, BeamSpecies::Proton, 1.055, -1},
  {4954, 4955, BeamSpecies::Proton, 1.055, -1},
  {4957, 4958, BeamSpecies::Proton, 1.055, -1},
  {4960, 4961, BeamSpecies::Proton, 1.055, -1},
  {4963, 4963, BeamSpecies::Proton, 1.055, -1},
  {4993, 5000, BeamSpecies::Proton, 1.055, -1},
  {5003, 5003, BeamSpecies::Proton, 1.055, -1},
  {5005, 5007, BeamSpecies::Proton, 1.055, -1},
  {5009, 5011, BeamSpecies::Proton, 1.055, -1},
  // --- pbar 1.000 GeV/c ---
  {5014, 5035, BeamSpecies::Proton, 1.000, -1},
  {5037, 5040, BeamSpecies::Proton, 1.000, -1},
  {5042, 5050, BeamSpecies::Proton, 1.000, -1},
  // --- pbar 0.933 GeV/c ---
  {5053, 5059, BeamSpecies::Proton, 0.933, -1},
  {5062, 5063, BeamSpecies::Proton, 0.933, -1},
  {5065, 5080, BeamSpecies::Proton, 0.933, -1},
  {5082, 5082, BeamSpecies::Proton, 0.933, -1},
  {5085, 5086, BeamSpecies::Proton, 0.933, -1},
  {5088, 5088, BeamSpecies::Proton, 0.933, -1},
  {5090, 5091, BeamSpecies::Proton, 0.933, -1},
  {5096, 5105, BeamSpecies::Proton, 0.933, -1},
  // --- pbar 0.870 GeV/c ---
  {5108, 5109, BeamSpecies::Proton, 0.870, -1},
  {5112, 5114, BeamSpecies::Proton, 0.870, -1},
  // --- 1.170 GeV/c ---
  {5118, 5120, BeamSpecies::Kaon, 1.170, -1},
  // --- pi+ 1.109 GeV/c ---
  {5179, 5182, BeamSpecies::Pion, 1.109, +1},
  {5184, 5188, BeamSpecies::Pion, 1.109, +1},
  {5190, 5192, BeamSpecies::Pion, 1.109, +1},
  {5194, 5194, BeamSpecies::Pion, 1.109, +1},
  // --- pi+ 1.073 GeV/c ---
  {5197, 5202, BeamSpecies::Pion, 1.073, +1},
  {5204, 5204, BeamSpecies::Pion, 1.073, +1},
  {5206, 5207, BeamSpecies::Pion, 1.073, +1},
  {5209, 5210, BeamSpecies::Pion, 1.073, +1},
  // --- pi+ 1.037 GeV/c ---
  {5213, 5222, BeamSpecies::Pion, 1.037, +1},
  // --- pi+ 1.000 GeV/c ---
  {5225, 5235, BeamSpecies::Pion, 1.000, +1},
  // --- pi+ 0.966 GeV/c ---
  {5238, 5239, BeamSpecies::Pion, 0.966, +1},
  {5241, 5245, BeamSpecies::Pion, 0.966, +1},
  {5250, 5253, BeamSpecies::Pion, 0.966, +1},
  {5255, 5257, BeamSpecies::Pion, 0.966, +1},
  // --- pi- 0.983 GeV/c ---
  {5260, 5260, BeamSpecies::Pion, 0.983, -1},
  {5262, 5267, BeamSpecies::Pion, 0.983, -1},
  {5269, 5271, BeamSpecies::Pion, 0.983, -1},
  // --- pi- 1.019 GeV/c ---
  {5274, 5275, BeamSpecies::Pion, 1.019, -1},
  {5277, 5277, BeamSpecies::Pion, 1.019, -1},
  {5288, 5293, BeamSpecies::Pion, 1.019, -1},
  // --- pi- 1.055 GeV/c ---
  {5296, 5297, BeamSpecies::Pion, 1.055, -1},
  {5299, 5305, BeamSpecies::Pion, 1.055, -1},
  // --- pi- 1.091 GeV/c ---
  {5308, 5310, BeamSpecies::Pion, 1.091, -1},
  {5312, 5316, BeamSpecies::Pion, 1.091, -1},
  // --- pi- 1.127 GeV/c ---
  {5319, 5326, BeamSpecies::Pion, 1.127, -1},
  // --- pi+ 1.019 GeV/c ---
  {5330, 5336, BeamSpecies::Pion, 1.019, +1},
  // --- pi+ 0.983 GeV/c ---
  {5339, 5345, BeamSpecies::Pion, 0.983, +1},
  // --- pi+ 1.055 GeV/c ---
  {5348, 5354, BeamSpecies::Pion, 1.055, +1},
  // --- pi+ 1.091 GeV/c ---
  {5357, 5362, BeamSpecies::Pion, 1.091, +1},
};

Bool_t
IsKnownParticle(BeamSpecies s)
{
  return s == BeamSpecies::Pion
      || s == BeamSpecies::Kaon
      || s == BeamSpecies::Proton;
}

std::unordered_map<UInt_t, BeamRunCondition>
BuildTable(Bool_t* ok)
{
  std::unordered_map<UInt_t, BeamRunCondition> map;
  *ok = true;

  for (const auto& r : kBeamRunRanges) {
    if (r.first_run_num > r.last_run_num) {
      spdlog::error("BeamRunCondition: invalid range {}-{}",
                    r.first_run_num, r.last_run_num);
      *ok = false;
      continue;
    }
    if (!IsKnownParticle(r.particle)) {
      spdlog::error("BeamRunCondition: invalid particle in range {}-{}",
                    r.first_run_num, r.last_run_num);
      *ok = false;
      continue;
    }
    if (!(r.momentum_gev_c > 0.) || !std::isfinite(r.momentum_gev_c)) {
      spdlog::error("BeamRunCondition: invalid momentum in range {}-{} ({})",
                    r.first_run_num, r.last_run_num, r.momentum_gev_c);
      *ok = false;
      continue;
    }
    if (r.charge != -1 && r.charge != 1) {
      spdlog::error("BeamRunCondition: invalid charge in range {}-{} ({})",
                    r.first_run_num, r.last_run_num, r.charge);
      *ok = false;
      continue;
    }
    for (UInt_t n = r.first_run_num; n <= r.last_run_num; ++n) {
      if (map.find(n) != map.end()) {
        spdlog::error("BeamRunCondition: overlapping run_num={}", n);
        *ok = false;
        continue;
      }
      BeamRunCondition c;
      c.run_num = n;
      c.particle = r.particle;
      c.momentum_gev_c = r.momentum_gev_c;
      c.charge = r.charge;
      map.emplace(n, c);
    }
  }
  return map;
}

const std::unordered_map<UInt_t, BeamRunCondition>&
Table()
{
  static Bool_t ok = true;
  static const auto table = BuildTable(&ok);
  static const Bool_t logged = [&]() {
    if (!ok)
      spdlog::error("BeamRunCondition: table validation failed at init");
    else
      spdlog::info("BeamRunCondition: loaded {} run entries", table.size());
    return true;
  }();
  (void)logged;
  return table;
}

void
ApplyUserParamOverrides(ResolvedBeamCondition& out)
{
  const auto& gUser = UserParamMan::GetInstance();
  if (gUser.Has("BeamMom")) {
    const Double_t mom = gUser.Get("BeamMom");
    if (mom > 0. && std::isfinite(mom)) {
      out.momentum_gev_c = mom;
      out.momentum_source = BeamConditionSource::UserParam;
    } else {
      spdlog::error("BeamRunCondition: run_num={} invalid BeamMom={}",
                    out.run_num, mom);
    }
  }
  if (gUser.Has("BeamParticle")) {
    const Double_t raw = gUser.Get("BeamParticle");
    if (!std::isfinite(raw) || raw != std::floor(raw)) {
      spdlog::error("BeamRunCondition: run_num={} BeamParticle={} "
                    "must be integer 0/1/2",
                    out.run_num, raw);
    } else {
      const Int_t code = static_cast<Int_t>(raw);
      if (code == 0 || code == 1 || code == 2) {
        out.particle = static_cast<BeamSpecies>(code);
        out.particle_source = BeamConditionSource::UserParam;
      } else {
        spdlog::error("BeamRunCondition: run_num={} BeamParticle={} "
                      "out of range (use 0=Pion, 1=Kaon, 2=Proton)",
                      out.run_num, code);
      }
    }
  }
  if (gUser.Has("BeamCharge")) {
    const Double_t raw = gUser.Get("BeamCharge");
    if (!std::isfinite(raw) || raw != std::floor(raw)) {
      spdlog::error("BeamRunCondition: run_num={} BeamCharge={} "
                    "must be integer ±1",
                    out.run_num, raw);
    } else {
      const Int_t code = static_cast<Int_t>(raw);
      if (code == -1 || code == 1) {
        out.charge = code;
        out.charge_source = BeamConditionSource::UserParam;
      } else {
        spdlog::error("BeamRunCondition: run_num={} BeamCharge={} "
                      "out of range (use -1 or +1)",
                      out.run_num, code);
      }
    }
  }
}

// Result of the last ResolveBeamCondition() call. The run table and UserParam do not change
// during a job, so a repeated run_num (every track / event of a run) returns this copy.
struct LastResolved
{
  Bool_t valid = false;
  ResolvedBeamCondition value;
};
LastResolved g_last_resolved;

void
LogResolvedOnce(const ResolvedBeamCondition& r)
{
  static std::unordered_set<UInt_t> logged;
  if (!logged.insert(r.run_num).second)
    return;

  const Bool_t any = r.ValidParticle() || r.ValidMomentum() || r.ValidCharge()
      || r.particle_source != BeamConditionSource::None
      || r.momentum_source != BeamConditionSource::None
      || r.charge_source != BeamConditionSource::None;
  if (!any) {
    spdlog::warn("BeamRunCondition: run_num={} unresolved "
                 "(no run-table entry, no BeamParticle / BeamMom / BeamCharge)",
                 r.run_num);
    return;
  }
  const char* charge_str = r.ValidCharge()
      ? (*r.charge > 0 ? "+1" : "-1")
      : "none";
  if (r.ValidMomentum()) {
    spdlog::info("BeamRunCondition: run_num={} particle={} momentum={:.3f} GeV/c "
                 "charge={} particle_source={} momentum_source={} charge_source={}",
                 r.run_num, ToString(r.particle), *r.momentum_gev_c, charge_str,
                 ToString(r.particle_source), ToString(r.momentum_source),
                 ToString(r.charge_source));
  } else {
    spdlog::info("BeamRunCondition: run_num={} particle={} momentum=none "
                 "charge={} particle_source={} momentum_source={} charge_source={}",
                 r.run_num, ToString(r.particle), charge_str,
                 ToString(r.particle_source), ToString(r.momentum_source),
                 ToString(r.charge_source));
  }
}

} // namespace

//_____________________________________________________________________________
const char*
ToString(BeamSpecies species)
{
  switch (species) {
    case BeamSpecies::Pion:    return "Pion";
    case BeamSpecies::Kaon:    return "Kaon";
    case BeamSpecies::Proton:  return "Proton";
    case BeamSpecies::Unknown: return "Unknown";
  }
  return "Invalid";
}

//_____________________________________________________________________________
const char*
ToString(BeamConditionSource source)
{
  switch (source) {
    case BeamConditionSource::None:              return "None";
    case BeamConditionSource::RunTable:          return "RunTable";
    case BeamConditionSource::UserParam:         return "UserParam";
  }
  return "Invalid";
}

//_____________________________________________________________________________
std::optional<BeamRunCondition>
FindBeamRunCondition(UInt_t run_num)
{
  const auto& table = Table();
  const auto it = table.find(run_num);
  if (it == table.end())
    return std::nullopt;
  return it->second;
}

//_____________________________________________________________________________
std::optional<Double_t>
BeamMassGeV(BeamSpecies species)
{
  switch (species) {
    case BeamSpecies::Pion:    return pdg::PionMass();
    case BeamSpecies::Kaon:    return pdg::KaonMass();
    case BeamSpecies::Proton:  return pdg::ProtonMass();
    case BeamSpecies::Unknown: return std::nullopt;
  }
  return std::nullopt;
}

//_____________________________________________________________________________
// Priority (strongest first): 1) BeamMom / BeamParticle / BeamCharge (UserParam)
// 2) run table. A run without a table entry stays unresolved unless UserParam
// gives the missing item. Normal jobs should not need BeamCharge.
ResolvedBeamCondition
ResolveBeamCondition(UInt_t run_num)
{
  if (g_last_resolved.valid && g_last_resolved.value.run_num == run_num)
    return g_last_resolved.value;

  ResolvedBeamCondition out;
  out.run_num = run_num;
  out.particle = BeamSpecies::Unknown;
  out.particle_source = BeamConditionSource::None;
  out.momentum_source = BeamConditionSource::None;
  out.charge_source = BeamConditionSource::None;

  if (const auto hit = FindBeamRunCondition(run_num)) {
    out.particle = hit->particle;
    out.particle_source = BeamConditionSource::RunTable;
    out.momentum_gev_c = hit->momentum_gev_c;
    out.momentum_source = BeamConditionSource::RunTable;
    out.charge = hit->charge;
    out.charge_source = BeamConditionSource::RunTable;
  }

  ApplyUserParamOverrides(out);
  LogResolvedOnce(out);
  g_last_resolved.valid = true;
  g_last_resolved.value = out;
  return out;
}

//_____________________________________________________________________________
Int_t
BeamChargeWithFallback(UInt_t run_num, Int_t fallback, const char* caller)
{
  const ResolvedBeamCondition beam = ResolveBeamCondition(run_num);
  if (beam.ValidCharge())
    return *beam.charge;

  static std::unordered_set<UInt_t> warned;
  if (warned.insert(run_num).second) {
    const char* who = (caller && caller[0]) ? caller : "BeamChargeWithFallback";
    spdlog::warn("{}: beam charge unresolved for run_num={}; "
                 "falling back to charge={:+d} "
                 "(set BeamCharge or extend BeamRunCondition table)",
                 who, run_num, fallback);
  }
  return fallback;
}

//_____________________________________________________________________________
Bool_t
ValidateBeamRunConditionTable()
{
  Bool_t ok = true;
  const auto table = BuildTable(&ok);
  if (!ok)
    return false;
  for (const auto& kv : table) {
    if (kv.first != kv.second.run_num) {
      spdlog::error("BeamRunCondition: key/run_num mismatch {} vs {}",
                    kv.first, kv.second.run_num);
      ok = false;
    }
    if (!IsKnownParticle(kv.second.particle)) {
      spdlog::error("BeamRunCondition: bad particle at run_num={}", kv.first);
      ok = false;
    }
    if (!kv.second.momentum_gev_c
        || !(*kv.second.momentum_gev_c > 0.)
        || !std::isfinite(*kv.second.momentum_gev_c)) {
      spdlog::error("BeamRunCondition: bad momentum at run_num={}", kv.first);
      ok = false;
    }
    if (!kv.second.charge
        || (*kv.second.charge != -1 && *kv.second.charge != 1)) {
      spdlog::error("BeamRunCondition: bad charge at run_num={}", kv.first);
      ok = false;
    }
  }
  return ok;
}
