#ifndef HiggsAnalysis_CombinedLimit_CombineHS3Helpers_h
#define HiggsAnalysis_CombinedLimit_CombineHS3Helpers_h

// Internal helpers shared by the HS3 JSON exporters and importers. Not installed, not part of the
// dictionary.

#include <RooFitHS3/JSONIO.h>
#include <RooFitHS3/RooJSONFactoryWSTool.h>
#include <RooFit/Detail/JSONInterface.h>

#include "../interface/CombineHS3Channel.h"

#include "RooAbsArg.h"
#include "RooAbsCollection.h"
#include "RooAbsPdf.h"
#include "RooGlobalFunc.h"
#include "RooRealVar.h"
#include "RooWorkspace.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace CombineHS3 {

/// True if kLo ~ 1/kHi, i.e. log(kLo) ~ -log(kHi), within the given absolute/relative log tolerance.
inline bool approxSymmetricKappas(double kLo, double kHi, double absLogTol = 1e-10, double relLogTol = 1e-10)
{
   // kappas must be positive and finite
   if (!(kLo > 0.0) || !(kHi > 0.0))
      return false;
   if (!std::isfinite(kLo) || !std::isfinite(kHi))
      return false;

   const double a = std::log(kLo);
   const double b = std::log(kHi);

   // symmetric if a ~ -b  <=>  (a + b) ~ 0
   const double diff = std::abs(a + b);
   const double scale = std::max(std::abs(a), std::abs(b)); // 0 if both ~1
   return diff <= std::max(absLogTol, relLogTol * scale);
}

/// Look up the RooRealVar `parName` in the tool's workspace, or create and import it.
inline RooRealVar &getOrMakeParameter(RooJSONFactoryWSTool *tool, std::string const &parName, double init = 1.0,
                                      double lo = 0.0, double hi = 10.0)
{
   if (auto *arg = tool->workspace()->arg(parName.c_str())) {
      auto *rrv = dynamic_cast<RooRealVar *>(arg);
      if (!rrv)
         throw std::runtime_error("HS3 import: parameter '" + parName +
                                  "' exists but is not RooRealVar");
      return *rrv;
   }
   RooRealVar rrv(parName.c_str(), parName.c_str(), init, lo, hi);
   tool->workspace()->import(rrv, RooFit::RecycleConflictNodes()); // the workspace keeps its own copy
   return *dynamic_cast<RooRealVar *>(tool->workspace()->arg(parName.c_str()));
}

/// In HS3, the "parameter" of a histosys or normsys is the name of a plain parameter. A coefficient
/// that is not a RooRealVar (e.g. RooProduct(alpha, c)) cannot be written exactly, so the export
/// stops with an error.
inline void requirePlainModifierParameter(RooAbsArg const &par, std::string const &pdfName,
                                          std::string const &sampleName, const char *modType)
{
   if (dynamic_cast<RooRealVar const *>(&par))
      return;
   RooJSONFactoryWSTool::error(std::string("HS3 export of pdf '") + pdfName + "', sample '" + sampleName + "': " +
                               modType + " coefficient '" + par.GetName() + "' is a " + par.ClassName() +
                               ", not a plain RooRealVar; an HS3 modifier \"parameter\" must be a scalar free "
                               "parameter.");
}

/// Name of the constraint pdf of `theta`, to be written as the "constraint" of a modifier ("" = none).
/// The constraint is looked up in this order:
///   1. the constraint in the product of the channel that is being exported (channelConstraintOf),
///   2. the workspace pdf "<theta>_Pdf" (the name ShapeTools.py gives every constraint),
///   3. only with `searchAll`: the first pdf that depends on theta and on none of `observables`.
/// Step 3 is off for normfactor parameters (rateParams). They may have no constraint, and the search
/// would then return another channel, because `observables` are those of this channel only.
/// The result is cached per parameter in `cache`. The constraint is queued for export.
inline std::string resolveConstraintPdfName(RooJSONFactoryWSTool *tool, RooAbsArg const &theta,
                                            RooAbsCollection const &observables,
                                            std::map<std::string, std::string> &cache, bool searchAll = true)
{
   const std::string thetaName(theta.GetName());
   auto cached = cache.find(thetaName);
   if (cached != cache.end())
      return cached->second;

   RooWorkspace *ws = tool->workspace();
   RooAbsPdf const *constraint = channelConstraintOf(theta);

   if (auto *byName = constraint ? nullptr : ws->pdf((thetaName + "_Pdf").c_str())) {
      if (byName->dependsOn(theta))
         constraint = byName;
   }

   if (!constraint && searchAll) {
      for (auto *arg : ws->allPdfs()) {
         auto *pdf = dynamic_cast<RooAbsPdf *>(arg);
         if (!pdf || !pdf->dependsOn(theta))
            continue;
         if (pdf->dependsOn(observables))
            continue;
         constraint = pdf;
         break;
      }
   }

   std::string name;
   if (constraint) {
      name = constraint->GetName();
      // The constraint has to be in the JSON. It is queued by hand, because these exporters switch
      // autoExportDependants() off.
      tool->queueExport(*constraint);
   }
   cache[thetaName] = name;
   return name;
}

/// Append a normsys modifier on `theta` with the given kappas and constraint name ("" = none) to `mods`,
/// and queue theta for export.
inline void writeNormSys(RooJSONFactoryWSTool *tool, RooFit::Detail::JSONNode &mods, RooAbsArg const &theta,
                         double kappaLo, double kappaHi, std::string const &constraint)
{
   auto &m = mods.append_child().set_map();
   m["name"] << theta.GetName();
   m["parameter"] << theta.GetName();
   m["type"] << "normsys";
   if (!constraint.empty())
      m["constraint"] << constraint;
   auto &data = m["data"].set_map();
   data["lo"] << kappaLo;
   data["hi"] << kappaHi;
   tool->queueExport(theta);
}

/// Write a constant factor of a sample: a normfactor on a constant parameter with that value. (Plain
/// ROOT does not read a number in "parameter".) Parameters are global in the JSON, so `name` has to
/// be unique in the model; a sample name alone is not, it repeats in every channel.
/// The importers read it like any other normfactor.
inline void writeConstNormFactor(RooJSONFactoryWSTool *tool, RooFit::Detail::JSONNode &mods, std::string name,
                                 double value)
{
   if (!RooJSONFactoryWSTool::isValidName(name)) { // a RooConstVar named like its value ("0.5")
      name = "const_" + name;
      std::replace_if(name.begin(), name.end(), [](unsigned char c) { return !std::isalnum(c); }, '_');
   }
   auto &m = mods.append_child().set_map();
   m["name"] << name;
   m["parameter"] << name;
   m["type"] << "normfactor";
   tool->queueExportTemporary(new RooRealVar(name.c_str(), name.c_str(), value)); // constant, no range
}

/// The values of a JSON sequence of numbers.
inline std::vector<double> readDoubleArray(RooFit::Detail::JSONNode const &arr)
{
   std::vector<double> out;
   out.reserve(arr.num_children());
   for (const auto &c : arr.children()) {
      out.push_back(c.val_double());
   }
   return out;
}

/// True if the node is a counting channel: one axis with one bin, one content value per sample and
/// only yield modifiers. The counting importer takes these nodes, the shape importers leave them.
inline bool isSingleBinCountingDist(RooFit::Detail::JSONNode const &elem)
{
   auto const *axes = elem.find("axes");
   if (!axes || axes->num_children() != 1)
      return false;
   for (auto const &ax : axes->children()) {
      if (ax.has_child("edges")) {
         if (ax["edges"].num_children() != 2) // two edges == one bin
            return false;
      } else {
         auto const *nb = ax.find("nbins");
         if (!nb || nb->val_int() != 1)
            return false;
         // the count axis n_obs_bin<b> is unbounded above (written as null); a 1-bin shape
         // channel (CMS_TH1obs_<channel>, [0, 1]) is not
         auto const *mx = ax.find("max");
         if (mx && !mx->is_null())
            return false;
      }
   }

   auto const *samples = elem.find("samples");
   if (!samples || samples->num_children() == 0)
      return false;
   for (auto const &s : samples->children()) {
      auto const *data = s.find("data");
      if (!data || !data->has_child("contents") || (*data)["contents"].num_children() != 1)
         return false;
      if (auto const *mods = s.find("modifiers")) {
         for (auto const &m : mods->children()) {
            std::string const mtype = m["type"].val();
            if (mtype != "normsys" && mtype != "normfactor" && mtype != "custom")
               return false;
         }
      }
   }
   return true;
}

} // namespace CombineHS3

#endif
