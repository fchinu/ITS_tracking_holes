#include "DataFormatsITSMFT/TimeDeadMap.h"
#include <TFile.h>
#include <TString.h>
#include <cstdint>
#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>

// Dead half-staves as [first, last] chip IDs, per dead-chip set. HS-U is GeometryTGeo half-stave 1
// (O2's ITS DCS parser numbers a stave's chips HS-L first, then HS-U). A middle-layer half-stave is
// 4 modules x 14 chips = 56 chips, an outer-layer one 7 x 14 = 98. Phi: mean of the chip centres.
//   "L5" -> deadmap.root: 10 HS-U spread evenly in phi (staves ~4.2 apart, i.e. ~36 deg), as five
//   back-to-back pairs (stave s and s + 21, 180 deg apart). Chip IDs: 6480 + 196 * stave + 98.
//     L5_02 HS-U: chips  6970..7067,  phi  23.58 deg
//     L5_06 HS-U: chips  7754..7851,  phi  57.86 deg
//     L5_11 HS-U: chips  8734..8831,  phi 100.72 deg
//     L5_15 HS-U: chips  9518..9615,  phi 135.00 deg
//     L5_19 HS-U: chips 10302..10399, phi 169.29 deg
//     L5_23 HS-U: chips 11086..11183, phi 203.58 deg (L5_02 HS-U + 180 deg)
//     L5_27 HS-U: chips 11870..11967, phi 237.86 deg (L5_06 HS-U + 180 deg)
//     L5_32 HS-U: chips 12850..12947, phi 280.72 deg (L5_11 HS-U + 180 deg)
//     L5_36 HS-U: chips 13634..13731, phi 315.00 deg (L5_15 HS-U + 180 deg)
//     L5_40 HS-U: chips 14418..14515, phi 349.29 deg (L5_19 HS-U + 180 deg)
//   "L3" -> deadmap_L3.root
//     L3_11 HS-U: chips 1720..1775, phi 176.24 deg
//     L3_23 HS-U: chips 3064..3119, phi 356.24 deg (L3_11 HS-U + 180 deg)
const std::map<std::string, std::vector<std::pair<uint16_t, uint16_t>>> kDeadChipRanges = {
    {"L5", {{6970, 7067}, {7754, 7851}, {8734, 8831}, {9518, 9615}, {10302, 10399},
            {11086, 11183}, {11870, 11967}, {12850, 12947}, {13634, 13731}, {14418, 14515}}},
    {"L3", {{1720, 1775}, {3064, 3119}}},
};

void build_deadmap(const char* set = "L5")
{
    const auto ranges = kDeadChipRanges.find(set);
    if (ranges == kDeadChipRanges.end()) {
        std::cerr << "unknown dead-chip set " << set << std::endl;
        return;
    }
    std::vector<uint16_t> deadChipsVec;
    for (const auto& [first, last] : ranges->second) {
        for (uint16_t chip = first; chip <= last; ++chip) {
            deadChipsVec.push_back(chip); // plain chip IDs: no 0x8000 range encoding
        }
    }

    o2::itsmft::TimeDeadMap deadmap;
    deadmap.setMapVersion("4");
    // An empty time-dependent entry at orbit 0 (the MC's first orbit): decodeMap does nothing
    // on an empty time-dependent map, static part included.
    deadmap.fillMap(0, {});
    deadmap.fillMap(deadChipsVec);

    const TString fileName = std::string(set) == "L5" ? "deadmap.root" : Form("deadmap_%s.root", set);
    TFile deadmapFile(fileName, "RECREATE");
    deadmapFile.WriteObject(&deadmap, "ccdb_object");
    deadmapFile.Close();
    std::cout << fileName << ": " << deadChipsVec.size() << " dead chips" << std::endl;
}
