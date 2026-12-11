#include "../interface/CMSHistFuncWrapper.h"
#include <vector>
#include <ostream>
#include "RooRealProxy.h"
#include "RooAbsData.h"
#include "RooArgSet.h"
#include "RooAbsReal.h"
#include "TH1F.h"

#define HFVERBOSE 0

CMSHistFuncWrapper::CMSHistFuncWrapper()
    : pfunc_(nullptr), perr_(nullptr), initialized_(false) {
  idx_ = 0;
}

CMSHistFuncWrapper::CMSHistFuncWrapper(const char* name, const char* title, RooRealVar& x,
              CMSHistFunc & func, CMSHistErrorPropagator & err, unsigned idx)
    : RooAbsReal(name, title),
      x_("x", "", this, x),
      func_("func", "", this, func),
      err_("err", "", this, err, true, false),
      idx_(idx),
      sentry_(TString(name) + "_sentry", ""),
      pfunc_(nullptr),
      perr_(nullptr),
      initialized_(false) {
  cache_ = func.cache();
}

CMSHistFuncWrapper::CMSHistFuncWrapper(CMSHistFuncWrapper const& other, const char* name)
    : RooAbsReal(other, name),
      x_("x", this, other.x_),
      func_("func", this, other.func_),
      err_("err", this, other.err_),
      cache_(other.cache_),
      idx_(other.idx_),
      sentry_(name ? TString(name) + "_sentry" : TString(other.GetName())+"_sentry", ""),
      pfunc_(nullptr),
      perr_(nullptr),
      initialized_(false) {
}

void CMSHistFuncWrapper::initialize() const {
  if (initialized_) return;
  sentry_.SetName(TString(this->GetName()) + "_sentry");
  pfunc_ = dynamic_cast<CMSHistFunc const*>(&(func_.arg()));
  perr_ = dynamic_cast<CMSHistErrorPropagator *>(err_.absArg());
  auto sentry_args = perr_->getSentryArgs();
  for (RooAbsArg *arg : *sentry_args) {
    sentry_.addArg(*arg);
  }
  sentry_.setValueDirty();
  initialized_ = true;
}

void CMSHistFuncWrapper::updateCache() const {
  initialize();

  // The ErrorPropagator will send a dirty flag whenever we need to update the cache
  if (!sentry_.good()) {
    perr_->applyErrorShifts(idx_, pfunc_->cache(), cache_);
    // cache_.CropUnderflows();
#if HFVERBOSE > 2
    std::cout << "Updated cache from CMSHistFunc:\n";
    pfunc_->cache().Dump();
    std::cout << "After shifts and cropping:\n";
    cache_.Dump();
#endif
  }
  sentry_.reset();
}

Double_t CMSHistFuncWrapper::evaluate() const {
  updateCache();
  return cache_.GetAt(x_);

}

void CMSHistFuncWrapper::printMultiline(std::ostream& os, Int_t contents,
                                 Bool_t verbose, TString indent) const {
  RooAbsReal::printMultiline(os, contents, verbose, indent);
  std::cout << ">> Current cache:\n";
  cache_.Dump();
  std::cout << ">> Sentry: " << sentry_.good() << "\n";
  sentry_.Print("v");
}

Int_t CMSHistFuncWrapper::getAnalyticalIntegral(RooArgSet& allVars,
                                         RooArgSet& analVars,
                                         const char* rangeName) const {
  // analyticalIntegral only knows the full-range integral
  if (rangeName && (x_.min(rangeName) != x_.min() || x_.max(rangeName) != x_.max())) return 0;
  if (matchArgs(allVars, analVars, x_)) return 1;
  return 0;
}

Double_t CMSHistFuncWrapper::analyticalIntegral(Int_t code,
                                         const char* rangeName) const {
  switch (code) {
    case 1: {
      updateCache();
      return cache_.IntegralWidth();
    }
  }

  assert(0);
  return 0;
}

#include "../interface/CombineHS3Config.h"
#ifdef COMBINE_HAS_HS3
#include "RooFitHS3/RooJSONFactoryWSTool.h"
#include "RooFitHS3/JSONIO.h"
#include "static_execute.h"

namespace {
using RooFit::Detail::JSONNode;

// CMSHistFuncWrapper is only used for plots (see --no-wrappers): it gives the shape of one process
// with the autoMCStats correction of the CMSHistErrorPropagator applied. The likelihood does not
// depend on it. text2workspace still imports one per process into the workspace, so ROOT tries
// to export every one of them.
//
// The exporter cannot simply decline. RooJSONFactoryWSTool::exportObject creates the
// {"name": ...} node before it looks for an exporter, and that node stays if the exporter returns
// false. So the wrapper is written as a plain histogram with its values at the time of the export,
// with ROOT's "step" type (as ROOT's RooHistFunc exporter does). It is read back as a RooHistFunc.
//
// The histogram is fixed: it does not follow the parameters any more. Writing the real dependence
// would repeat what the histfactory_dist of the channel already contains.
class CMSHistFuncWrapperStreamer : public RooFit::JSONIO::Exporter {
public:
   // The servers (the CMSHistFunc, the CMSHistErrorPropagator, the observable) are not exported
   // with the wrapper. The histogram does not refer to them, and the first two have no exporter of
   // their own, so ROOT would fail on them.
   bool autoExportDependants() const override { return false; }
   std::string const &key() const override
   {
      static const std::string keystring = "step";
      return keystring;
   }
   bool exportObject(RooJSONFactoryWSTool *tool, const RooAbsArg *p, JSONNode &elem) const override
   {
     auto const *wrapper = dynamic_cast<const CMSHistFuncWrapper *>(p);
     if (!wrapper) return false;

     wrapper->updateCache();
     auto const &c = wrapper->cache();

     // exportHisto() takes the number of bins from the observable, not from the array. The observable
     // can have another binning than this wrapper, so a temporary copy with the right number of bins
     // is used. The model observable is not changed.
     auto const *xOrig = dynamic_cast<RooRealVar const *>(&wrapper->getXVar());
     if (!xOrig) return false;
     RooRealVar xTmp(xOrig->GetName(), xOrig->GetTitle(), xOrig->getMin(), xOrig->getMax());
     xTmp.setBins(static_cast<int>(c.fullsize()));
     RooArgSet obs(xTmp);
     tool->exportHisto(obs, c.fullsize(), c.Values().data(), elem["data"].set_map());
     // When read back, the RooHistFunc depends on the real observable. It is exported here as well,
     // so that a second export gives the same JSON.
     tool->queueExport(*xOrig);
     elem["type"] << key();
     return true;
   }
};

STATIC_EXECUTE([]() {
  using namespace RooFit::JSONIO;
  registerExporter<CMSHistFuncWrapperStreamer>(CMSHistFuncWrapper::Class(), false);
});
}  // namespace

#undef HFVERBOSE
#endif // COMBINE_HAS_HS3
