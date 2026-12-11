// Loading of HS3 JSON input files (combine <file>.json): see interface/CombineHS3Input.h.
#include "../interface/CombineHS3Config.h"
#ifdef COMBINE_HAS_HS3
#include "../interface/CombineHS3Input.h"

#include "../interface/RooSimultaneousOpt.h"

#include <RooAbsCategoryLValue.h>
#include <RooArgList.h>
#include <RooArgSet.h>
#include <RooMsgService.h>
#include <RooProdPdf.h>
#include <RooSimultaneous.h>
#include <RooWorkspace.h>
#include <RooFitHS3/RooJSONFactoryWSTool.h>
#include <RooStats/ModelConfig.h>

#include <TString.h>

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <typeinfo>
#include <utility>
#include <vector>

namespace {
// ROOT's import takes as global observables the constant parameters that only constraint terms
// depend on. This fails for a channel that contains the constraints its modifiers name
// (CombineHS3Channel.h) and is a factor of a product: the product counts all parameters of that
// factor as parameters of the channel, so these constants end up among the nuisance parameters.
void fixGlobalObservables(RooWorkspace &w)
{
  for (TObject *obj : w.allGenericObjects()) {
    auto *mc = dynamic_cast<RooStats::ModelConfig *>(obj);
    if (!mc || !mc->GetPdf() || !mc->GetObservables() || !mc->GetNuisanceParameters()) continue;
    RooArgSet obs(*mc->GetObservables());
    RooArgSet channelPars;
    std::unique_ptr<RooArgSet> comps{mc->GetPdf()->getComponents()};
    for (RooAbsArg *c : *comps) {
      if (!dynamic_cast<RooAbsPdf *>(c) || dynamic_cast<RooProdPdf *>(c) || dynamic_cast<RooSimultaneous *>(c)) continue;
      if (!c->dependsOn(obs)) continue;
      RooArgSet pars;
      c->getParameters(&obs, pars);
      channelPars.add(pars, /*silent=*/true);
    }
    // The "aux_distributions" of the likelihood (the external constraints of the ModelConfig) are
    // constraints that no channel depends on (RooSimultaneousOpt::exportJSON). They are put into a
    // channel product. This is where text2workspace has them, and what ROOT does from 6.42 on.
    // Their parameters are added to the parameters of the model.
    RooArgSet auxPars;
    if (auto const *ext = mc->GetExternalConstraints(); ext && !ext->empty()) {
      RooArgList channels;
      if (auto *sim = dynamic_cast<RooSimultaneous *>(mc->GetPdf())) {
        for (auto const &state : sim->indexCat())
          if (RooAbsPdf *chan = sim->getPdf(state.first.c_str())) channels.add(*chan, /*silent=*/true);
      } else channels.add(*mc->GetPdf());
      for (RooAbsArg *chan : channels) {
        auto *prod = dynamic_cast<RooProdPdf *>(chan);
        if (!prod || typeid(*prod) != typeid(RooProdPdf)) continue;
        RooArgSet missing;
        for (RooAbsArg *c : *ext)
          if (!comps->containsInstance(*c)) missing.add(*c);
        prod->addPdfs(missing);
        break;
      }
      for (RooAbsArg *c : *ext) {
        RooArgSet pars;
        c->getParameters(&obs, pars);
        auxPars.add(pars, /*silent=*/true);
      }
    }
    RooArgSet nuis, globs;
    if (mc->GetGlobalObservables()) globs.add(*mc->GetGlobalObservables());
    const std::size_t nGlobs = globs.size();
    for (RooAbsArg *p : *mc->GetNuisanceParameters())
      (p->isConstant() && !channelPars.find(*p) ? globs : nuis).add(*p);
    const std::size_t nNuis = nuis.size();
    for (RooAbsArg *p : auxPars) {
      if (mc->GetParametersOfInterest() && mc->GetParametersOfInterest()->find(*p)) continue;
      (p->isConstant() ? globs : nuis).add(*p, /*silent=*/true);
    }
    if (globs.size() == nGlobs && nuis.size() == nNuis) continue;
    mc->SetNuisanceParameters(nuis);
    mc->SetGlobalObservables(globs);
  }
}
} // namespace

RooWorkspace *CombineHS3::importWorkspace(std::string const &fileName)
{
  auto *w = new RooWorkspace("w");
  RooJSONFactoryWSTool tool(*w);
  RooMsgService::instance().setGlobalKillBelow(RooFit::WARNING);
  tool.importJSON(fileName);
  RooMsgService::instance().setGlobalKillBelow(RooFit::INFO);
  fixGlobalObservables(*w);
  return w;
}

RooSimultaneousOpt *CombineHS3::makeSimultaneousOpt(RooWorkspace &w, RooStats::ModelConfig &mc, RooSimultaneous &pdf,
                                                    std::string const &fileName, int verbose)
{
  RooArgList extraConstrs;
  // autoMCStats constraints (prop_bin<channel>_bin...) per channel index, in channel order
  // (bin number, constraint) per channel index
  std::map<int, std::vector<std::pair<long, RooAbsArg *>>> bbConstrs;
  // adding cats to observables
  RooArgSet obsWithCats(*mc.GetObservables());
  obsWithCats.add(w.allCats(), /*silent=*/true);
  mc.SetObservables(obsWithCats);
  // After the import, a channel contains the constraints that its modifiers name
  // (CombineHS3Channel.h). It can itself be a factor of a channel product of text2workspace,
  // which holds the other constraints. In a model from text2workspace the channels of the
  // RooSimultaneousOpt contain no constraints; all of them are extra constraints. The imported
  // model is brought into that form here: the channels go in without constraints, and the
  // constraints are added as extra constraints (sorted below).
  //
  // The likelihood is the same either way. The order matters for the fit: CachingSimNLL passes
  // the parameters to the minimizer in the order in which it finds the constraints, and the path
  // Minuit takes depends on that order.
  auto *optpdf = new RooSimultaneousOpt(TString(mc.GetPdf()->GetName())+"_opt", pdf.GetTitle(),
                                        const_cast<RooAbsCategoryLValue &>(pdf.indexCat()));
  for (auto const &a : pdf.attributes()) optpdf->setAttribute(a.c_str());
  for (auto const &a : pdf.stringAttributes()) optpdf->setStringAttribute(a.first.c_str(), a.second.c_str());
  std::unique_ptr<RooAbsCategoryLValue> cat{static_cast<RooAbsCategoryLValue *>(pdf.indexCat().Clone())};
  for (int ic = 0, nc = cat->numBins(nullptr); ic < nc; ++ic) {
    cat->setBin(ic);
    RooAbsPdf *chan = pdf.getPdf(cat->getLabel());
    if (!chan) continue;
    RooAbsPdf *core = chan;
    if (auto *prod = dynamic_cast<RooProdPdf *>(chan); prod && typeid(*prod) == typeid(RooProdPdf)) {
      RooAbsPdf *obsPart = nullptr; RooArgList cons; bool flat = true;
      // the channel's product, and inside it the product of the channel with the constraints
      // that its modifiers name
      while (flat && prod && typeid(*prod) == typeid(RooProdPdf)) {
        obsPart = nullptr;
        for (RooAbsArg *f : prod->pdfList()) {
          auto *fp = static_cast<RooAbsPdf *>(f);
          if (fp->dependsOn(obsWithCats)) { if (obsPart) flat = false; obsPart = fp; }
          else if (auto *nested = dynamic_cast<RooProdPdf *>(fp)) {
            // a product of constraints, e.g. text2workspace's pdfbins_bin<channel>
            for (RooAbsArg *c : nested->pdfList()) {
              if (dynamic_cast<RooProdPdf *>(c)) flat = false;
              else cons.add(*c, /*silent=*/true);
            }
          } else cons.add(*fp, /*silent=*/true);
        }
        prod = dynamic_cast<RooProdPdf *>(obsPart);
      }
      if (flat && obsPart) {
        core = obsPart;
        const std::string bbPrefix = std::string("prop_bin") + cat->getCurrentLabel() + "_bin";
        for (RooAbsArg *c : cons) {
          const std::string cname = c->GetName();
          if (cname.rfind(bbPrefix, 0) == 0)
            bbConstrs[cat->getCurrentIndex()].emplace_back(
                std::strtol(cname.c_str() + bbPrefix.size(), nullptr, 10), c);
          else extraConstrs.add(*c, /*silent=*/true);
        }
      }
    }
    optpdf->addPdf(*core, cat->getLabel());
  }
  // Not added below: the constraints that the importers put into a channel. They were taken out
  // of the channels above and must not be added twice.
  std::unique_ptr<RooArgSet> modelComponents{pdf.getComponents()};
  // Not added either: the constraints that only the channels of another model use (e.g. the
  // autoMCStats constraints of the b-only model, CombineHS3BBLite.h).
  RooArgSet otherComponents;
  for (RooAbsArg *arg : w.allPdfs()) {
    auto *other = dynamic_cast<RooSimultaneous *>(arg);
    if (!other || other == &pdf) continue;
    std::unique_ptr<RooArgSet> comps{other->getComponents()};
    otherComponents.add(*comps, /*silent=*/true);
  }
  for (RooAbsArg *arg : w.allPdfs()) {
    auto *cpdf = dynamic_cast<RooAbsPdf *>(arg);

    // skip if cpdf is not a pdf
    if (!cpdf || cpdf == optpdf || dynamic_cast<RooProdPdf *>(cpdf)) continue;

    // skip if cpdf depends on a observable
    if (cpdf->dependsOn(*mc.GetObservables())) continue;

    // skip if a channel already contains it (taken out of the channels above)
    if (modelComponents->find(*cpdf)) continue;

    // skip if only another model contains it
    if (otherComponents.find(*cpdf)) continue;

    extraConstrs.add(*cpdf, /*silent=*/true);
  }
  // Sort the constraints by the order of the nuisance parameters in the imported ModelConfig.
  // This is the order of the nuisance parameter domain in the JSON, which ROOT writes sorted by
  // name (combineCards sorts the systematics of a datacard the same way). A constraint is placed
  // by the first nuisance parameter among its direct servers. Constraints without one come after
  // the others, in their old order.
  {
    std::map<std::string, std::size_t> rank;
    std::size_t k = 0;
    if (mc.GetNuisanceParameters())
      for (RooAbsArg *p : *mc.GetNuisanceParameters()) rank.emplace(p->GetName(), k++);
    std::vector<std::pair<std::size_t, RooAbsArg *>> keyed;
    for (RooAbsArg *c : extraConstrs) {
      std::size_t key = rank.size();
      for (RooAbsArg *s : c->servers()) {
        auto it = rank.find(s->GetName());
        if (it != rank.end()) key = std::min(key, it->second);
      }
      keyed.emplace_back(key, c);
    }
    std::stable_sort(keyed.begin(), keyed.end(),
                     [](auto const &a, auto const &b) { return a.first < b.first; });
    RooArgList sorted;
    for (auto const &kc : keyed) sorted.add(*kc.second);
    extraConstrs.removeAll();
    extraConstrs.add(sorted);
    // text2workspace adds the autoMCStats constraints after the datacard's, channel by
    // channel in category index order, bin by bin (a bin's per-process terms in the
    // channel's order).
    for (auto &bb : bbConstrs) {
      std::stable_sort(bb.second.begin(), bb.second.end(),
                       [](auto const &a, auto const &b) { return a.first < b.first; });
      for (auto const &bc : bb.second) extraConstrs.add(*bc.second, /*silent=*/true);
    }
  }
  // for channels that are not products (fixGlobalObservables could not put them into one)
  if (auto const *ext = mc.GetExternalConstraints()) extraConstrs.add(*ext, /*silent=*/true);
  if (extraConstrs.getSize() > 0) {
    if (verbose > 1)
      std::cout << "Attaching " << extraConstrs.getSize() << " constraint PDFs from JSON import." << std::endl;
    optpdf->addExtraConstraints(extraConstrs);
  }
  if (!optpdf->importChannelMasksJSON(fileName.c_str(), w)) {
    throw std::invalid_argument("Invalid misc.CMS.channel_masks in " + fileName);
  }
  return optpdf;
}
#endif // COMBINE_HAS_HS3
