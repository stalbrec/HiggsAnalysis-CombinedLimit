#ifndef CMSHistSum_h
#define CMSHistSum_h
#include <ostream>
#include <vector>
#include <memory>
#include "RooAbsReal.h"
#include "RooArgSet.h"
#include "RooListProxy.h"
#include "RooRealProxy.h"
#include "Rtypes.h"
#include "TH1F.h"
#include "FastTemplate_Old.h"
#include "SimpleCacheSentry.h"
#include "CMSHistFunc.h"
#include "CMSHistV.h"

class CMSHistSum : public RooAbsReal {
private:
  struct BarlowBeeston {
    bool init = false;
    std::vector<unsigned> use;
    std::vector<double> dat;
    std::vector<double> valsum;
    std::vector<double> toterr;
    std::vector<double> res;
    std::vector<double> gobs;
    std::vector<RooRealVar*> push_res;
  };
public:

  CMSHistSum();

  CMSHistSum(const char* name, const char* title, RooRealVar& x,
                         RooArgList const& funcs, RooArgList const& coeffs);

  CMSHistSum(CMSHistSum const& other, const char* name = 0);

  TObject* clone(const char* newname) const override {
    return new CMSHistSum(*this, newname);
  }

  ~CMSHistSum() override {;}

  Double_t evaluate() const override;

  std::map<std::string, Double_t> getProcessNorms() const;

  RooArgList * setupBinPars(double poissonThreshold);

  std::unique_ptr<RooArgSet> getSentryArgs() const;

  void printMultiline(std::ostream& os, Int_t contents, Bool_t verbose,
                      TString indent) const override;

  Int_t getAnalyticalIntegral(RooArgSet& allVars, RooArgSet& analVars,
                              const char* rangeName = 0) const override;

  Double_t analyticalIntegral(Int_t code, const char* rangeName = 0) const override;

  void setData(RooAbsData const& data) const;

  void setAnalyticBarlowBeeston(bool flag) const;

  inline FastHisto const& cache() const { return cache_; }

  RooArgList const& coefList() const { return coeffpars_; }
  // RooArgList const& funcList() const { return funcs_; }

  // Per-process views (CMSHistSumWrapper), in the same order as coefList().
  // Uses the wrappers stored in the workspace if there are any, otherwise
  // they are created on first call and owned by this object.
  RooArgList wrapperList() const;

  // Fill result with the current shape of process idx, including its share
  // of the bin-wise shifts
  void fillProcessShape(unsigned idx, FastHisto& result) const;

  RooAbsReal const& getXVar() const { return x_.arg(); }

  static void EnableFastVertical();
  friend class CMSHistV<CMSHistSum>;

  void injectExternalMorph(int idx, CMSExternalMorph& morph);

  void runBarlowBeeston() const;


public:
  /// Number of processes and morph parameters
  unsigned nProcs() const { return static_cast<unsigned>(n_procs_); }
  unsigned nMorphs() const { return static_cast<unsigned>(n_morphs_); }

  /// Number of bins and bin width (cache_ carries the binning)
  unsigned nBins() const { return static_cast<unsigned>(cache_.size()); }
  double binWidth(unsigned ibin) const { return cache_.GetWidth(static_cast<int>(ibin)); }

  /// True if external morphs were attached (not supported by the HistFactory-style exporter)
  bool hasExternalMorphs() const
  {
    return (external_morphs_.getSize() > 0) || (!external_morph_indices_.empty());
  }

  /// Coefficient parameter for a given process
  RooAbsReal const* coeffAt(unsigned iproc) const
  {
    if (iproc >= coeffpars_.size()) return nullptr;
    return static_cast<const RooAbsReal*>(&(coeffpars_[iproc]));
  }  
  
  /// Morphing parameter by global morph index (may be null before init()).
  RooAbsReal const* morphPar(unsigned imorph) const
  {
    if (imorph >= morphpars_.size()) return nullptr;
    return static_cast<RooAbsReal*>(morphpars_.at(imorph));
  }

  /// Returns the storage index of the nominal template for a process.
  int processField(unsigned iproc) const
  {
    return process_fields_.at(static_cast<std::size_t>(iproc));
  }

  /// Returns the storage index base for morph templates for a given (process,morph).
  /// -1 means: this process does not have that morph.
  int morphCode(unsigned iproc, unsigned imorph) const
  {
    return vmorph_fields_.at(iproc * n_morphs_ + imorph);
  }

  bool isMorphUsed(unsigned iproc, unsigned imorph) const
  {
    return (morphCode(iproc,imorph) >= 0);
  }

  /// Nominal template (FastTemplate) for a process
  FastTemplate nominalTemplate(unsigned iproc, bool density=true) const
  {
    FastTemplate retval (storage_.at(processField(iproc)));
    if(!density){
      for(size_t i=0; i<nBins(); ++i){
        retval[i] *= binWidth(i);
      }
    }
    return retval;
  }

  /// The template of a process at morph parameter +1 (up) or -1 (down). If the object was built in
  /// this session, this is the input template (inputStorage_). Otherwise it is computed from the
  /// stored sum and diff, as updateCache() does at +-1.
  FastTemplate morphTemplate(unsigned iproc, unsigned imorph, bool up, bool density=true) const;
  FastTemplate upTemplate(unsigned iproc, unsigned imorph, bool density=true) const
  {
    return morphTemplate(iproc, imorph, true, density);
  }
  FastTemplate downTemplate(unsigned iproc, unsigned imorph, bool density=true) const
  {
    return morphTemplate(iproc, imorph, false, density);
  }

  /// True if setupBinPars created Barlow-Beeston-lite parameters (autoMCStats threshold >= 0)
  bool hasBinPars() const { return binpars_.getSize() > 0; }
  /// Barlow-Beeston-lite bin types per bin and process (read-only, HS3 export).
  std::vector<std::vector<unsigned>> const &binTypes() const { return bintypes_; }
  RooArgList const &binParList() const { return binpars_; }
  /// For the HS3 import of the autoMCStats term that is written as a sample with only an
  /// unconstrained `shapefactor`. Adds scale[j] * pars[j] (in events) to the sum of the processes in
  /// bin j, for every bin with an entry in `pars` (nullptr = no term), before the final
  /// CropUnderflows.
  /// Cannot be used together with setupBinPars(), nor in a bin that has parameters from
  /// setImportedBinPars(). Has to be called before the first evaluation.
  void setAdditiveBinPars(std::vector<RooAbsReal *> const &pars, std::vector<double> const &scale,
                          std::string const &sampleName, std::string const &modifierName);
  /// For the HS3 import of the per-process autoMCStats bin parameters (bin types 2 and 3; 4 = none).
  /// `types` has the format of binTypes(), with {0} for a bin without such parameters. `pars` are in
  /// the order of binParList(): by bin, then by process.
  /// Has to be called before the first evaluation.
  void setImportedBinPars(std::vector<std::vector<unsigned>> const &types, RooArgList const &pars);
  /// Bin j's parameter from setAdditiveBinPars(), or nullptr; empty if none were set.
  std::vector<RooAbsReal const *> additiveBinPars() const;
  /// Bin j's scale (in events) from setAdditiveBinPars().
  std::vector<double> additiveBinScale() const;
  std::string const &additiveSampleName() const { return addsample_; }
  std::string const &additiveModifierName() const { return addmodifier_; }

  /// Per-bin MC stat errors for a process
  FastTemplate binErrors(unsigned iproc, bool density=true) const
  {
    FastTemplate retval = binerrors_.at(iproc);
    if(!density){
      for(size_t i=0; i<nBins(); ++i){
        retval[i] *= binWidth(i);
      }
    }
    return retval;
  }

protected:
  RooRealProxy x_;

  RooListProxy morphpars_;
  RooListProxy coeffpars_;
  RooListProxy binpars_;

  int n_procs_;
  int n_morphs_;

  std::vector<FastTemplate> storage_;  // All nominal and vmorph templates
  std::vector<FastTemplate> inputStorage_; //! storage_ before the sum/diff conversion (HS3 export), not persisted
  std::vector<int> process_fields_; // indices for process templates in storage_
  std::vector<int> vmorph_fields_; // indices for vmorph templates in storage_

  std::vector<FastTemplate> binerrors_; // Bin errors for each process

  std::vector<CMSHistFunc::VerticalSetting> vtype_; // Vertical morphing type for each process
  std::vector<double> vsmooth_par_; // Vertical morphing smooth region for each process

  mutable std::vector<CMSHistFunc const*> vfuncstmp_; //!
  mutable std::vector<RooAbsReal const*> vcoeffpars_; //!
  mutable std::vector<RooAbsReal const*> vmorphpars_; //!
  mutable std::vector<std::vector<RooAbsReal *>> vbinpars_; //!
  std::vector<std::vector<unsigned>> bintypes_;

  mutable std::vector<double> coeffvals_; //!

  mutable std::vector<FastHisto> compcache_; //!
  // Final template of each process (exp'd and rescaled for LogQuadLinear, cropped)
  mutable std::vector<FastHisto> finalcache_;  //!
  mutable FastHisto staging_; //!
  mutable FastHisto valsum_; //!
  mutable FastHisto cache_;

  mutable std::vector<double> err2sum_; //!
  mutable std::vector<double> toterr_;  //!
  mutable std::vector<std::vector<double>> scaledbinmods_; //!

  mutable SimpleCacheSentry sentry_; //!
  mutable SimpleCacheSentry binsentry_; //!

  mutable std::vector<double> data_; //!

  mutable BarlowBeeston bb_; //!

  mutable bool initialized_; //! not to be serialized

  mutable bool analytic_bb_; //! not to be serialized

  mutable std::vector<double> vertical_prev_vals_; //! not to be serialized
  mutable int fast_mode_; //! not to be serialized
  static bool enable_fast_vertical_; //! not to be serialized

  RooListProxy external_morphs_;
  std::vector<int> external_morph_indices_;

  // setAdditiveBinPars(): addpars_[k] acts on bin addbins_[k] with density scale addscale_[k]
  RooListProxy addpars_;
  std::vector<int> addbins_;
  std::vector<double> addscale_;
  std::string addsample_;
  std::string addmodifier_;

  inline int& morphField(int const& ip, int const& iv) {
    return vmorph_fields_[ip * n_morphs_ + iv];
  }

  void initialize() const;
  void updateCache() const;

  void updateMorphs() const;


 private:
  ClassDefOverride(CMSHistSum,3)
};

#endif
