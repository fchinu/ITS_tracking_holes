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
//   "L5" -> deadmap.root
//     L5_19 HS-U: chips 10302..10399, phi 169.29 deg
//     L5_40 HS-U: chips 14418..14515, phi 349.29 deg (L5_19 HS-U + 180 deg)
//   "L3" -> deadmap_L3.root
//     L3_11 HS-U: chips 1720..1775, phi 176.24 deg
//     L3_23 HS-U: chips 3064..3119, phi 356.24 deg (L3_11 HS-U + 180 deg)
const std::map<std::string, std::vector<std::pair<uint16_t, uint16_t>>> kDeadChipRanges = {
    {"L5", {{10302, 10399}, {14418, 14515}}},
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
