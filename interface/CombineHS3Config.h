#ifndef HiggsAnalysis_CombinedLimit_CombineHS3Config_h
#define HiggsAnalysis_CombinedLimit_CombineHS3Config_h

// The HS3 JSON code is compiled only with a ROOT that has the RooFit::JSONIO features it uses.
// COMBINE_HAS_HS3 is defined in that case. The same version is in CMakeLists.txt.
#include <RVersion.h>

#if ROOT_VERSION_CODE >= ROOT_VERSION(6, 40, 0)
#define COMBINE_HAS_HS3 1
#endif

#endif
