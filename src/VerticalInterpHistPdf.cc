#include "../interface/VerticalInterpHistPdf.h"

#include <cassert>
#include <memory>

#include "RooFit.h"
#include "RooGlobalFunc.h"

#include "RooRealVar.h"
#include "RooMsgService.h"
#include "RooAbsData.h"

//#define TRACE_CALLS
#ifdef TRACE_CALLS
#include "../interface/ProfilingTools.h"
#define TRACEME()   PerfCounter::add( __PRETTY_FUNCTION__ );
#else
#define TRACEME() 
#endif


#define PATCH_FOR_HZZ_TEMPLATES
#ifdef PATCH_FOR_HZZ_TEMPLATES
#include "RooHistPdf.h"
#include "RooDataHist.h"
#include "../interface/utils.h"
namespace {
    std::unique_ptr<TH1> safeCreateHist2D(RooAbsPdf *pdf, const RooRealVar &x, const RooRealVar &y, bool conditional) {
        if (!pdf->getAttribute("safeCreateHist2D:ok") && typeid(*pdf) == typeid(RooHistPdf)) {
            RooHistPdf *hpdf = static_cast<RooHistPdf *>(pdf);
            RooDataHist &dataHist = hpdf->dataHist();
            bool ok = true;
            for (int i = 0; i < 2; ++i) {
                const RooRealVar *v = (i ? &y : &x);
                RooRealVar* lvarg = dynamic_cast<RooRealVar*>(dataHist.get()->find(v->GetName()));
                const RooAbsBinning* binning = lvarg->getBinningPtr(0);
                if (binning->numBins() != lvarg->numBins() || 
                    binning->binLow(0) != lvarg->getMin()  ||
                    binning->binHigh(binning->numBins()-1) != lvarg->getMax()) {
                    std::cout << "ERROR: inconsistent binning of RooDataHist " << dataHist.GetName() << ", var  " << lvarg->GetName() << std::endl;
                    std::cout << "  bins: " << binning->numBins() << " (binning) vs " << lvarg->numBins() << " (var)" << std::endl;
                    std::cout << "  min:  " << binning->binLow(0) << " (binning) vs " << lvarg->getMin() << " (var)" << std::endl;
                    std::cout << "  max:  " << binning->binHigh(binning->numBins()-1) << " (binning) vs " << lvarg->getMax() << " (var)" << std::endl;
                    ok = false;
                }
            }
            if (!ok) {
                std::cout << "BINNED DATASET: " << std::endl;
                utils::printRDH(&dataHist);
                const RooAbsBinning* xbinning = x.getBinningPtr(0);
                const RooAbsBinning* ybinning = y.getBinningPtr(0);
                if (x.numBins() != xbinning->numBins()) assert(0);
                if (y.numBins() != ybinning->numBins()) assert(0);
                double xdelta = x.getMin() - xbinning->binLow(0);
                double ydelta = y.getMin() - ybinning->binLow(0);
                double * xarray = xbinning->array(),  * yarray = ybinning->array();
                std::vector<double> xbins(xarray, xarray+(x.numBins()+1));
                std::vector<double> ybins(yarray, yarray+(y.numBins()+1));
                for (double &xe : xbins) xe += xdelta;
                for (double &ye : ybins) ye += ydelta;
                std::unique_ptr<TH1> hist(new TH2F("","",x.numBins(),&xbins[0],y.numBins(),&ybins[0]));
                TH2F *h2d = static_cast<TH2F*>(hist.get()); h2d->SetDirectory(0);
                TAxis *xaxis = h2d->GetXaxis(), * yaxis = h2d->GetYaxis();
                for (unsigned int id = 0, nd = dataHist.numEntries(); id < nd; ++id) {
                    const RooArgSet *point = dataHist.get(id);
                    double weight = dataHist.weight();
                    double xval = point->getRealValue(x.GetName());
                    double yval = point->getRealValue(y.GetName());
                    int bx = xaxis->FindBin(xval);
                    int by = yaxis->FindBin(yval);
                    if (bx == 0 || bx > x.numBins() || fabs(xaxis->GetBinCenter(bx)-xval) > 1e-4*std::max(1.0,std::abs(xval))) {
                        std::cout << "ERROR: dataset entry inconsistent with bin center along X" << std::endl;
                        point->Print("V");
                        assert(0); 
                    }
                    if (by == 0 || by > y.numBins() || fabs(yaxis->GetBinCenter(by)-yval) > 1e-4*std::max(1.0,std::abs(yval))) {
                        std::cout << "ERROR: dataset entry inconsistent with bin center along Y" << std::endl;
                        point->Print("V");
                        assert(0); 
                    }
                    h2d->Fill(xval,yval,weight); 
                }
                std::cout << "RECOVERED TEMPLATE FROM SLOW FILL" << std::endl;
                return hist;
            } else {
                pdf->setAttribute("safeCreateHist2D:ok");
            }
        }
        const RooCmdArg &cond = conditional ? RooFit::ConditionalObservables(RooArgSet(x)) : RooCmdArg::none();
        return std::unique_ptr<TH1>(pdf->createHistogram("", x, RooFit::YVar(y), cond, RooFit::Scaling(false)));
    }
}
#endif

ClassImp(VerticalInterpHistPdf)


//_____________________________________________________________________________
VerticalInterpHistPdf::VerticalInterpHistPdf(const char *name, const char *title, const RooRealVar &x, const RooArgList& inFuncList, const RooArgList& inCoefList, Double_t smoothRegion, Int_t smoothAlgo) :
  RooAbsPdf(name,title),
  _x("x","Independent variable",this,const_cast<RooRealVar&>(x)),
  _funcList("funcList","List of pdfs",this),
  _coefList("coefList","List of coefficients",this), // we should get shapeDirty when coefficients change
  _smoothRegion(smoothRegion),
  _smoothAlgo(smoothAlgo)
{ 

  if (inFuncList.getSize()!=2*inCoefList.getSize()+1) {
    coutE(InputArguments) << "VerticalInterpHistPdf::VerticalInterpHistPdf(" << GetName() 
			  << ") number of pdfs and coefficients inconsistent, must have Nfunc=1+2*Ncoef" << std::endl ;
    assert(0);
  }

  for (RooAbsArg *func : inFuncList) {
    RooAbsPdf *pdf = dynamic_cast<RooAbsPdf*>(func);
    if (!pdf) {
      coutE(InputArguments) << "ERROR: VerticalInterpHistPdf::VerticalInterpHistPdf(" << GetName() << ") function  " << func->GetName() << " is not of type RooAbsPdf" << std::endl;
      assert(0);
    }
    std::unique_ptr<RooArgSet> params{pdf->getParameters(RooArgSet(x))};
    if (params->getSize() > 0) {
      coutE(InputArguments) << "ERROR: VerticalInterpHistPdf::VerticalInterpHistPdf(" << GetName() << ") pdf  " << func->GetName() << " has some parameters." << std::endl;
      assert(0);
    }
    _funcList.add(*func) ;
  }

  for (RooAbsArg *coef : inCoefList) {
    if (!dynamic_cast<RooAbsReal*>(coef)) {
      coutE(InputArguments) << "ERROR: VerticalInterpHistPdf::VerticalInterpHistPdf(" << GetName() << ") coefficient " << coef->GetName() << " is not of type RooAbsReal" << std::endl;
      assert(0);
    }
    _coefList.add(*coef) ;    
  }
}




//_____________________________________________________________________________
VerticalInterpHistPdf::VerticalInterpHistPdf(const VerticalInterpHistPdf& other, const char* name) :
  RooAbsPdf(other,name),
  _x("x",this,other._x),
  _funcList("funcList",this,other._funcList),
  _coefList("coefList",this,other._coefList),
  _smoothRegion(other._smoothRegion),
  _smoothAlgo(other._smoothAlgo)
{
  // Copy constructor
}


//_____________________________________________________________________________
Double_t VerticalInterpHistPdf::evaluate() const 
{
  if (!_cacheTotal) setupCaches();
#if 0
  printf("Evaluate called for x %f, cache status %d: ", _x.arg().getVal(), _sentry.good());
  int ndim = _coefList.getSize();
  for (int i = 0; i < ndim; ++i) { 
    RooAbsReal *rar = dynamic_cast<RooAbsReal *>(_coefList.at(i));
    printf("%s = %+6.4f  ", rar->GetName(), rar->getVal());
  }
  std::cout << std::endl;
#endif

  if (!_sentry.good()) syncTotal();
  int nbin = _cacheTotal->GetNbinsX(), ibin = _cacheTotal->FindBin(_x);
  if (ibin < 1) ibin = 1;
  else if (ibin > nbin) ibin = nbin;
  return _cacheTotal->GetBinContent(ibin);
}


void VerticalInterpHistPdf::syncComponent(int i) const {
    RooAbsPdf *pdfi = dynamic_cast<RooAbsPdf *>(_funcList.at(i));
    _cacheSingle[i] = std::unique_ptr<TH1>{
        pdfi->createHistogram("", dynamic_cast<const RooRealVar &>(_x.arg()), RooFit::Scaling(false))};
    _cacheSingle[i]->SetDirectory(0);
    if (_cacheSingle[i]->Integral("width")) { _cacheSingle[i]->Scale(1.0/_cacheSingle[i]->Integral("width")); }
    if (i > 0) {
        for (int b = 1, nb = _cacheSingle[i]->GetNbinsX(); b <= nb; ++b) {
            double y  = _cacheSingle[i]->GetBinContent(b);
            double y0 = _cacheSingle[0]->GetBinContent(b);
            if (_smoothAlgo < 0) {
                if (y > 0 && y0 > 0) {
                    double logk = log(y/y0);
                    // odd numbers correspond to up variations, even numbers to down variations,
                    // and down variations need -log(kappa) instead of log(kappa)
                    _cacheSingle[i]->SetBinContent(b, logk);
                } else {
                    _cacheSingle[i]->SetBinContent(b, 0);
                }
            } else {
                _cacheSingle[i]->SetBinContent(b, y - y0);
            }
        }
    }
    _cacheSingleGood[i] = true;
}

void VerticalInterpHistPdf::syncTotal() const {
    int ndim = _coefList.getSize();
    for (int i = 0; i < 2*ndim+1; ++i) {
        if (!_cacheSingleGood[i]) syncComponent(i);
    }
    for (int b = 1, nb = _cacheTotal->GetNbinsX(); b <= nb; ++b) {
        double val = _cacheSingle[0]->GetBinContent(b);
        int i = 0;
        for (RooAbsArg *coef : _coefList) {
            double dhi = _cacheSingle[2*i+1]->GetBinContent(b);
            double dlo = _cacheSingle[2*i+2]->GetBinContent(b);
            double x = dynamic_cast<RooAbsReal *>(coef)->getVal();
            double alpha = x * 0.5 * ((dhi-dlo) + (dhi+dlo)*smoothStepFunc(x));
            // alpha(0) = 0
            // alpha(+1) = dhi 
            // alpha(-1) = dlo
            // alpha(x >= +1) = |x|*dhi
            // alpha(x <= -1) = |x|*dlo
            // alpha is continuous and has continuous first and second derivative, as smoothStepFunc has them
            if (_smoothAlgo < 0) {
                val *= exp(alpha);
            } else {
                val += alpha; 
            }
            ++i;
        }    
        if (val <= 0) val = 1e-9;
        _cacheTotal->SetBinContent(b, val);
    }
    double norm = _cacheTotal->Integral("width");
    if (norm > 0) _cacheTotal->Scale(1.0/norm);
    _sentry.reset();
}

void VerticalInterpHistPdf::setupCaches() const {
    int ndim = _coefList.getSize();
    _cacheTotal = std::unique_ptr<TH1>{(dynamic_cast<const RooRealVar &>(_x.arg())).createHistogram("total")};
    _cacheTotal->SetDirectory(0);
    _cacheSingle.resize(2*ndim+1);
    _cacheSingleGood.resize(2*ndim+1);
    for (int i = 0; i < 2*ndim+1; ++i) { 
        _cacheSingle[i] = nullptr;
        _cacheSingleGood[i] = 0; 
        syncComponent(i);  
    } 
    if (_sentry.empty()) _sentry.addVars(_coefList); 
    syncTotal();
}

//=============================================================================================
ClassImp(FastVerticalInterpHistPdfBase)
ClassImp(FastVerticalInterpHistPdf)
ClassImp(FastVerticalInterpHistPdf2D)
ClassImp(FastVerticalInterpHistPdf3D)


//_____________________________________________________________________________
FastVerticalInterpHistPdfBase::FastVerticalInterpHistPdfBase() 
{
  // Default constructor
}


//_____________________________________________________________________________
FastVerticalInterpHistPdfBase::FastVerticalInterpHistPdfBase(const char *name, const char *title, const RooArgSet &obs, const RooArgList& inFuncList, const RooArgList& inCoefList, Double_t smoothRegion, Int_t smoothAlgo) :
  RooAbsPdf(name,title),
  _funcList("funcList","List of pdfs",this),
  _coefList("coefList","List of coefficients",this), // we should get shapeDirty when coefficients change
  _smoothRegion(smoothRegion),
  _smoothAlgo(smoothAlgo),
  _init(false),
  _morphs(), _morphParams()
{ 
  TRACEME()

  if (inFuncList.getSize()!=2*inCoefList.getSize()+1) {
    coutE(InputArguments) << "VerticalInterpHistPdf::VerticalInterpHistPdf(" << GetName() 
			  << ") number of pdfs and coefficients inconsistent, must have Nfunc=1+2*Ncoef" << std::endl ;
    assert(0);
  }

  for (RooAbsArg *func : inFuncList) {
    RooAbsPdf *pdf = dynamic_cast<RooAbsPdf*>(func);
    if (!pdf) {
      coutE(InputArguments) << "ERROR: VerticalInterpHistPdf::VerticalInterpHistPdf(" << GetName() << ") function  " << func->GetName() << " is not of type RooAbsPdf" << std::endl;
      assert(0);
    }
    RooArgSet *params = pdf->getParameters(obs);
    if (params->getSize() > 0) {
      coutE(InputArguments) << "ERROR: VerticalInterpHistPdf::VerticalInterpHistPdf(" << GetName() << ") pdf  " << func->GetName() << " has some parameters." << std::endl;
      assert(0);
    }
    delete params;
    _funcList.add(*func) ;
  }

  for (RooAbsArg *coef : inCoefList) {
    if (!dynamic_cast<RooAbsReal*>(coef)) {
      coutE(InputArguments) << "ERROR: VerticalInterpHistPdf::VerticalInterpHistPdf(" << GetName() << ") coefficient " << coef->GetName() << " is not of type RooAbsReal" << std::endl;
      assert(0);
    }
    _coefList.add(*coef) ;    
  }
}

//_____________________________________________________________________________
FastVerticalInterpHistPdfBase::FastVerticalInterpHistPdfBase(const FastVerticalInterpHistPdfBase& other, const char* name) :
  RooAbsPdf(other,name),
  _funcList("funcList",this,other._funcList),
  _coefList("coefList",this,other._coefList),
  _smoothRegion(other._smoothRegion),
  _smoothAlgo(other._smoothAlgo),
  _init(false),
  _morphs(other._morphs), _morphParams(other._morphParams)
{
  // Copy constructor
  _sentry.addVars(_coefList);
  _sentry.setValueDirty(); 
}

//_____________________________________________________________________________
bool FastVerticalInterpHistPdfBase::redirectServersHook(const RooAbsCollection &newServerList,
                                                        bool mustReplaceAll,
                                                        bool nameChange,
                                                        bool isRecursiveStep) {
  // _coefList has already been re-pointed at the new servers,
  // but _morphParams and _sentry still refer to the old coefficient objects.
  // Re-point _morphParams. The sentry can't be rebuilt yet: it tracks the parameters
  // below each coefficient, and a coefficient that is a function (e.g. a scaled nuisance)
  // may not have been redirected yet. Empty it and mark the cache dirty;
  // syncTotal() rebuilds it once the whole graph has been redirected.
  _morphParams.resize(_coefList.getSize());
  int i = 0;
  for (RooAbsArg *a : _coefList)
    _morphParams[i++] = dynamic_cast<RooAbsReal *>(a);
  _sentry.deps().removeAll();
  _sentry.setValueDirty();
  _init = false;
  return RooAbsPdf::redirectServersHook(newServerList, mustReplaceAll, nameChange, isRecursiveStep);
}

//_____________________________________________________________________________
FastVerticalInterpHistPdfBase::~FastVerticalInterpHistPdfBase() = default;


//_____________________________________________________________________________
Double_t FastVerticalInterpHistPdf::evaluate() const 
{
  TRACEME()
  if (_cache.size() == 0) setupCaches();
  if (!_sentry.good() || !_init) syncTotal();
  //return std::max<double>(1e-9, _cache.GetAt(_x));
  return _cache.GetAt(_x);
}

//_____________________________________________________________________________
Double_t FastVerticalInterpHistPdf2D::evaluate() const 
{
  TRACEME()
  if (_cache.size() == 0) setupCaches();

  if (!_sentry.good() || !_init) syncTotal();
  //return std::max<double>(1e-9, _cache.GetAt(_x, _y));
  return _cache.GetAt(_x, _y);
}
Double_t FastVerticalInterpHistPdf3D::evaluate() const 
{
  TRACEME()
  if (_cache.size() == 0) setupCaches();

  if (!_sentry.good() || !_init) syncTotal();
  //return std::max<double>(1e-9, _cache.GetAt(_x, _y));
  return _cache.GetAt(_x, _y, _z);
}



void FastVerticalInterpHistPdf::syncNominal() const {
    TRACEME()
    RooAbsPdf *pdf = dynamic_cast<RooAbsPdf *>(_funcList.at(0));
    const RooRealVar &x = dynamic_cast<const RooRealVar &>(_x.arg());
    std::unique_ptr<TH1> hist(pdf->createHistogram("", x, RooFit::Scaling(false)));
    hist->SetDirectory(0); 
    _cacheNominal = FastHisto(*hist);
    _cacheNominal.Normalize();
    if (_smoothAlgo < 0) {
        _cacheNominalLog = _cacheNominal;
        _cacheNominalLog.Log();
    }
}

void FastVerticalInterpHistPdf2D::syncNominal() const {
    TRACEME()
    RooAbsPdf *pdf = dynamic_cast<RooAbsPdf *>(_funcList.at(0));
    const RooRealVar &x = dynamic_cast<const RooRealVar &>(_x.arg());
    const RooRealVar &y = dynamic_cast<const RooRealVar &>(_y.arg());
#ifdef PATCH_FOR_HZZ_TEMPLATES
    std::unique_ptr<TH1> hist(::safeCreateHist2D(pdf,x,y,_conditional));
#else
    const RooCmdArg &cond = _conditional ? RooFit::ConditionalObservables(RooArgSet(x)) : RooCmdArg::none();
    std::unique_ptr<TH1> hist(pdf->createHistogram("", x, RooFit::YVar(y), cond, RooFit::Scaling(false)));
#endif
    hist->SetDirectory(0); 
    _cacheNominal = FastHisto2D(dynamic_cast<TH2F&>(*hist), _conditional);
    if (_conditional) _cacheNominal.NormalizeXSlices(); 
    else              _cacheNominal.Normalize(); 

    if (_smoothAlgo < 0) {
        _cacheNominalLog = _cacheNominal;
        _cacheNominalLog.Log();
    }
}


void FastVerticalInterpHistPdf3D::syncNominal() const {
    TRACEME()
    RooAbsPdf *pdf = dynamic_cast<RooAbsPdf *>(_funcList.at(0));
    const RooRealVar &x = dynamic_cast<const RooRealVar &>(_x.arg());
    const RooRealVar &y = dynamic_cast<const RooRealVar &>(_y.arg());
    const RooRealVar &z = dynamic_cast<const RooRealVar &>(_z.arg());
    const RooCmdArg &cond = _conditional ? RooFit::ConditionalObservables(RooArgSet(x)) : RooCmdArg::none();
    std::unique_ptr<TH1> hist(
        pdf->createHistogram("", x, RooFit::YVar(y), RooFit::ZVar(z), cond, RooFit::Scaling(false)));
    hist->SetDirectory(0); 
    _cacheNominal = FastHisto3D(dynamic_cast<TH3F&>(*hist), _conditional);
    if (_conditional) _cacheNominal.NormalizeXSlices(); 
    else              _cacheNominal.Normalize(); 

    if (_smoothAlgo < 0) {
        _cacheNominalLog = _cacheNominal;
        _cacheNominalLog.Log();
    }
}

void FastVerticalInterpHistPdfBase::syncMorph(Morph &out, const FastTemplate &nominal, FastTemplate &lo, FastTemplate &hi) const {
    if (_smoothAlgo < 0)  {
        hi.LogRatio(nominal); lo.LogRatio(nominal);
        //printf("Log-ratios for dimension %d: \n", dim);  hi.Dump(); lo.Dump();
    } else {
        hi.Subtract(nominal); lo.Subtract(nominal);
        //printf("Differences for dimension %d: \n", dim);  hi.Dump(); lo.Dump();
    }
    FastTemplate::SumDiff(hi, lo, out.sum, out.diff);
    //printf("Sum and diff for dimension %d: \n", dim);  out.sum.Dump(); out.diff.Dump();
}

void FastVerticalInterpHistPdf::syncComponents(int dim) const {
    TRACEME()
    RooAbsPdf *pdfHi = dynamic_cast<RooAbsPdf *>(_funcList.at(2*dim+1));
    RooAbsPdf *pdfLo = dynamic_cast<RooAbsPdf *>(_funcList.at(2*dim+2));
    const RooRealVar &x = dynamic_cast<const RooRealVar &>(_x.arg());
    std::unique_ptr<TH1> histHi(pdfHi->createHistogram("", x, RooFit::Scaling(false)));
    histHi->SetDirectory(nullptr);
    std::unique_ptr<TH1> histLo(pdfLo->createHistogram("", x, RooFit::Scaling(false)));
    histLo->SetDirectory(nullptr);

    FastHisto hi(*histHi), lo(*histLo); 
    //printf("Un-normalized templates for dimension %d: \n", dim);  hi.Dump(); lo.Dump();
    hi.Normalize(); lo.Normalize();
    //printf("Normalized templates for dimension %d: \n", dim);  hi.Dump(); lo.Dump();
    syncMorph(_morphs[dim], _cacheNominal, lo, hi);
}
void FastVerticalInterpHistPdf2D::syncComponents(int dim) const {
    RooAbsPdf *pdfHi = dynamic_cast<RooAbsPdf *>(_funcList.at(2*dim+1));
    RooAbsPdf *pdfLo = dynamic_cast<RooAbsPdf *>(_funcList.at(2*dim+2));
    const RooRealVar &x = dynamic_cast<const RooRealVar &>(_x.arg());
    const RooRealVar &y = dynamic_cast<const RooRealVar &>(_y.arg());
#ifdef PATCH_FOR_HZZ_TEMPLATES
    std::unique_ptr<TH1> histHi(::safeCreateHist2D(pdfHi,x,y,_conditional)); histHi->SetDirectory(0);
    std::unique_ptr<TH1> histLo(::safeCreateHist2D(pdfLo,x,y,_conditional)); histLo->SetDirectory(0);
#else
    const RooCmdArg &cond = _conditional ? RooFit::ConditionalObservables(RooArgSet(x)) : RooCmdArg::none();
    std::unique_ptr<TH1> histHi(pdfHi->createHistogram("", x, RooFit::YVar(y), cond, RooFit::Scaling(false)));
    histHi->SetDirectory(nullptr);
    std::unique_ptr<TH1> histLo(pdfLo->createHistogram("", x, RooFit::YVar(y), cond, RooFit::Scaling(false)));
    histLo->SetDirectory(nullptr);
#endif

    FastHisto2D hi(dynamic_cast<TH2&>(*histHi), _conditional), lo(dynamic_cast<TH2&>(*histLo), _conditional); 
    //printf("Un-normalized templates for dimension %d: \n", dim);  hi.Dump(); lo.Dump();
    if (_conditional) {
        hi.NormalizeXSlices(); lo.NormalizeXSlices();
    } else {
        hi.Normalize(); lo.Normalize();
    }
    //printf("Normalized templates for dimension %d: \n", dim);  hi.Dump(); lo.Dump();
    syncMorph(_morphs[dim], _cacheNominal, lo, hi);
}
void FastVerticalInterpHistPdf3D::syncComponents(int dim) const {
    RooAbsPdf *pdfHi = dynamic_cast<RooAbsPdf *>(_funcList.at(2*dim+1));
    RooAbsPdf *pdfLo = dynamic_cast<RooAbsPdf *>(_funcList.at(2*dim+2));
    const RooRealVar &x = dynamic_cast<const RooRealVar &>(_x.arg());
    const RooRealVar &y = dynamic_cast<const RooRealVar &>(_y.arg());
    const RooRealVar &z = dynamic_cast<const RooRealVar &>(_z.arg());
    const RooCmdArg &cond = _conditional ? RooFit::ConditionalObservables(RooArgSet(x)) : RooCmdArg::none();
    std::unique_ptr<TH1> histHi(
        pdfHi->createHistogram("", x, RooFit::YVar(y), RooFit::ZVar(z), cond, RooFit::Scaling(false)));
    histHi->SetDirectory(nullptr);
    std::unique_ptr<TH1> histLo(
        pdfLo->createHistogram("", x, RooFit::YVar(y), RooFit::ZVar(z), cond, RooFit::Scaling(false)));
    histLo->SetDirectory(nullptr);

    FastHisto3D hi(dynamic_cast<TH3&>(*histHi), _conditional), lo(dynamic_cast<TH3&>(*histLo), _conditional); 
    //printf("Un-normalized templates for dimension %d: \n", dim);  hi.Dump(); lo.Dump();
    if (_conditional) {
        hi.NormalizeXSlices(); lo.NormalizeXSlices();
    } else {
        hi.Normalize(); lo.Normalize();
    }
    //printf("Normalized templates for dimension %d: \n", dim);  hi.Dump(); lo.Dump();
    syncMorph(_morphs[dim], _cacheNominal, lo, hi);
}


void FastVerticalInterpHistPdfBase::syncTotal(FastTemplate &cache, const FastTemplate &cacheNominal, const FastTemplate &cacheNominalLog) const {
    TRACEME()
    /* === how the algorithm works, in theory ===
     * let  dhi = h_hi - h_nominal
     *      dlo = h_lo - h_nominal
     * and x be the morphing parameter
     * we define alpha = x * 0.5 * ((dhi-dlo) + (dhi+dlo)*smoothStepFunc(x));
     * which satisfies:
     *     alpha(0) = 0
     *     alpha(+1) = dhi 
     *     alpha(-1) = dlo
     *     alpha(x >= +1) = |x|*dhi
     *     alpha(x <= -1) = |x|*dlo
     *     alpha is continuous and has continuous first and second derivative, as smoothStepFunc has them
     * === and in practice ===
     * we already have computed the histogram for diff=(dhi-dlo) and sum=(dhi+dlo)
     * so we just do template += (0.5 * x) * (diff + smoothStepFunc(x) * sum)
     * ========================================== */

    // emptied by redirectServersHook()
    if (_sentry.empty())
      _sentry.addVars(_coefList);

    // start from nominal
    cache.CopyValues(_smoothAlgo < 0 ? cacheNominalLog : cacheNominal);
    //printf("Cache initialized to nominal template: \n");  cacheNominal.Dump();

    // apply all morphs one by one
    for (int i = 0, ndim = _coefList.getSize(); i < ndim; ++i) {
        double x = _morphParams[i]->getVal();
        double a = 0.5*x, b = smoothStepFunc(x);
        cache.Meld(_morphs[i].diff, _morphs[i].sum, a, b);    
        //printf("Merged transformation for dimension %d, x = %+5.3f, step = %.3f: \n", i, x, b);  cache.Dump();
    }

    // if necessary go back to linear scale
    if (_smoothAlgo < 0) {
        cache.Exp();
        //printf("Done exponential transformation\n");  cache.Dump();
    } else {
        cache.CropUnderflows();
    }
    
    // mark as done
    _sentry.reset();
    _init = true;
}

void FastVerticalInterpHistPdf::syncTotal() const {
    FastVerticalInterpHistPdfBase::syncTotal(_cache, _cacheNominal, _cacheNominalLog);

    // normalize the result
    _cache.Normalize(); 
    //printf("Normalized result\n");  _cache.Dump();
}

void FastVerticalInterpHistPdf2D::syncTotal() const {
    FastVerticalInterpHistPdfBase::syncTotal(_cache, _cacheNominal, _cacheNominalLog);
    // normalize the result
    if (_conditional) _cache.NormalizeXSlices(); 
    else              _cache.Normalize(); 
    //printf("Normalized result\n");  _cache.Dump();
}

void FastVerticalInterpHistPdf3D::syncTotal() const {
    FastVerticalInterpHistPdfBase::syncTotal(_cache, _cacheNominal, _cacheNominalLog);
    // normalize the result
    if (_conditional) _cache.NormalizeXSlices(); 
    else              _cache.Normalize(); 
    //printf("Normalized result\n");  _cache.Dump();
}


void FastVerticalInterpHistPdf::setupCaches() const {
    TRACEME()
    int ndim = _coefList.getSize();

    _morphs.resize(ndim);
    _morphParams.resize(ndim);
    syncNominal();
    //printf("Nominal template has been set up: \n");  _cacheNominal.Dump();
    int i = 0;
    for (RooAbsArg *a : _coefList) {
        _morphParams[i] = dynamic_cast<RooAbsReal *>(a);
        _morphs[i].sum.Resize(_cacheNominal.size());
        _morphs[i].diff.Resize(_cacheNominal.size());
        syncComponents(i);
        ++i;
    } 
    _cache = FastHisto(_cacheNominal);

    if (_sentry.empty()) _sentry.addVars(_coefList); 
    syncTotal();
}

void FastVerticalInterpHistPdf2D::setupCaches() const {
    TRACEME()
    int ndim = _coefList.getSize();

    _morphs.resize(ndim);
    _morphParams.resize(ndim);
    syncNominal();
    //printf("Nominal template has been set up: \n");  _cacheNominal.Dump();
    int i = 0;
    for (RooAbsArg *a : _coefList) {
        _morphParams[i] = dynamic_cast<RooAbsReal *>(a);
        _morphs[i].sum.Resize(_cacheNominal.size());
        _morphs[i].diff.Resize(_cacheNominal.size());
        syncComponents(i);
        ++i;
    } 
    _cache = FastHisto2D(_cacheNominal);

    if (_sentry.empty()) _sentry.addVars(_coefList); 
    syncTotal();
}
void FastVerticalInterpHistPdf3D::setupCaches() const {
    TRACEME()
    int ndim = _coefList.getSize();

    _morphs.resize(ndim);
    _morphParams.resize(ndim);
    syncNominal();
    //printf("Nominal template has been set up: \n");  _cacheNominal.Dump();
    int i = 0;
    for (RooAbsArg *a : _coefList) {
        _morphParams[i] = dynamic_cast<RooAbsReal *>(a);
        _morphs[i].sum.Resize(_cacheNominal.size());
        _morphs[i].diff.Resize(_cacheNominal.size());
        syncComponents(i);
        ++i;
    } 
    _cache = FastHisto3D(_cacheNominal);

    if (_sentry.empty()) _sentry.addVars(_coefList); 
    syncTotal();
}


FastVerticalInterpHistPdfV::FastVerticalInterpHistPdfV(const FastVerticalInterpHistPdf &hpdf, const RooAbsData &data, bool includeZeroWeights) :
    hpdf_(hpdf)
{
    // check init
    if (hpdf._cache.size() == 0) hpdf.setupCaches();
    if (!hpdf._sentry.good() || !hpdf._init) hpdf.syncTotal();
    // find bins
    std::vector<int> bins;
    RooArgSet obs(hpdf._x.arg());
    const RooRealVar &x = static_cast<const RooRealVar &>(*obs.first());
    bool aligned = true;
    for (int i = 0, n = data.numEntries(); i < n; ++i) {
        obs = *data.get(i);
        if (data.weight() == 0 && !includeZeroWeights) continue;
        int idx = hpdf._cache.FindBin(x.getVal());
        if (!bins.empty() && idx != bins.back() + 1) aligned = false;
        bins.push_back(idx);
    }
    if (aligned) {
        begin_ = bins.front();
        end_   = bins.back()+1;
        //std::cout << "Created FastVerticalInterpHistPdfV from " << hpdf.GetName() << ", aligned, " << (end_-begin_) << " bins." << std::endl;
    } else {
        nbins_ = bins.size();
        bins_.swap(bins);
        blocks_.clear();
        int start = bins_[0], istart = 0;
        for (int i = 1, n = bins_.size(); i < n; ++i) {
            if (bins_[i] != bins_[i-1]+1) { 
                blocks_.push_back(Block(istart,start,bins_[i-1]+1));
                start = bins_[i];
                istart = i;
            }
        }
        blocks_.push_back(Block(istart,start,bins_.back()+1));
        if (blocks_.size() < 4*bins_.size()) {
            //std::cout << "Created FastVerticalInterpHistPdfV from " << hpdf.GetName() << ", block-aligned, " << bins_.size() << " bins, " <<  blocks_.size() << " blocks." << std::endl;
            bins_.clear();
        } else {
            //std::cout << "Created FastVerticalInterpHistPdfV from " << hpdf.GetName() << ", non-aligned, " << bins_.size() << " bins, " <<  blocks_.size() << " blocks." << std::endl;
            blocks_.clear();
        }
    }
}

void FastVerticalInterpHistPdfV::fill(std::vector<Double_t> &out) const 
{
    if (!hpdf_._sentry.good()) hpdf_.syncTotal();
    if (begin_ != end_) {
        out.resize(end_-begin_);
        std::copy(& hpdf_._cache.GetBinContent(begin_), (&hpdf_._cache.GetBinContent(end_-1))+1, out.begin());
    } else if (!blocks_.empty()) {
        out.resize(nbins_);
        for (auto b : blocks_) std::copy(& hpdf_._cache.GetBinContent(b.begin), (&hpdf_._cache.GetBinContent(b.end-1))+1, out.begin()+b.index);
    } else {
        out.resize(bins_.size());
        for (int i = 0, n = bins_.size(); i < n; ++i) {
            // if ((int)hpdf_._cache.GetNbinsX()>bins_[i]) out[i] = hpdf_._cache.GetBinContent(bins_[i]);
            // else out[i] = 0;
            out[i] = hpdf_._cache.GetBinContent(bins_[i]);
        }
    }
}

//=============================================================================================
ClassImp(FastVerticalInterpHistPdf2Base)
ClassImp(FastVerticalInterpHistPdf2)
//ClassImp(FastVerticalInterpHistPdf2D)


//_____________________________________________________________________________
FastVerticalInterpHistPdf2Base::FastVerticalInterpHistPdf2Base() :
    _initBase(false)
{
  // Default constructor
}


//_____________________________________________________________________________
FastVerticalInterpHistPdf2Base::FastVerticalInterpHistPdf2Base(const char *name, const char *title, const RooArgSet &obs, const TList& inFuncList, const RooArgList& inCoefList, Double_t smoothRegion, Int_t smoothAlgo) :
  RooAbsPdf(name,title),
  _coefList("coefList","List of coefficients",this), // we should get shapeDirty when coefficients change
  _smoothRegion(smoothRegion),
  _smoothAlgo(smoothAlgo),
  _initBase(false),
  _morphs(), _morphParams()
{ 
  if (inFuncList.GetSize()!=2*inCoefList.getSize()+1) {
    coutE(InputArguments) << "VerticalInterpHistPdf::VerticalInterpHistPdf(" << GetName() 
			  << ") number of pdfs and coefficients inconsistent, must have Nfunc=1+2*Ncoef" 
                          << "while Nfunc= " << inFuncList.GetSize() << " and Ncoef= " << inCoefList.getSize() <<std::endl ;
    assert(0);
  }

  TIter funcIter(&inFuncList) ;
  TObject* func;
  while((func = (RooAbsArg*)funcIter.Next())) {
    TH1 *hist = dynamic_cast<TH1*>(func);
    RooAbsPdf *pdf = dynamic_cast<RooAbsPdf*>(func);
    if (!pdf && !hist) {
      coutE(InputArguments) << "ERROR: VerticalInterpHistPdf::VerticalInterpHistPdf(" << GetName() << ") function  " << func->GetName() << " is not of type TH1 or RooAbsPdf" << std::endl;
      assert(0);
    }
    if (pdf) {
        std::unique_ptr<RooArgSet> params{pdf->getParameters(obs)};
        if (params->getSize() > 0) {
          coutE(InputArguments) << "ERROR: VerticalInterpHistPdf::VerticalInterpHistPdf(" << GetName() << ") pdf  " << func->GetName() << " (" << func->ClassName()<<") has some parameters." << std::endl;
          obs.Print("");
          params->Print("");
          assert(0);
        }
    }
  }

  _coefList.add(inCoefList);
}

//_____________________________________________________________________________
FastVerticalInterpHistPdf2Base::FastVerticalInterpHistPdf2Base(const FastVerticalInterpHistPdf2Base& other, const char* name) :
  RooAbsPdf(other,name),
  _coefList("coefList", this, other._coefList),
  _smoothRegion(other._smoothRegion),
  _smoothAlgo(other._smoothAlgo),
  _initBase(false),
  _morphs(other._morphs), _morphParams(other._morphParams)
{
}

//_____________________________________________________________________________
FastVerticalInterpHistPdf2Base::FastVerticalInterpHistPdf2Base(const FastVerticalInterpHistPdfBase& other, const char* name) :
  RooAbsPdf(other,name),
  _coefList("coefList", this, other._coefList),
  _smoothRegion(other._smoothRegion),
  _smoothAlgo(other._smoothAlgo),
  _initBase(false),
  _morphs(), _morphParams()
{
  // Convert constructor
}


Bool_t FastVerticalInterpHistPdf2Base::importWorkspaceHook(RooWorkspace& ws) {
  _initBase = false;
  _morphParams.clear();
  _sentry.reset();
  return kFALSE;
}

bool FastVerticalInterpHistPdf2Base::redirectServersHook(const RooAbsCollection &newServerList,
                                                         bool mustReplaceAll,
                                                         bool nameChange,
                                                         bool isRecursiveStep) {
  // _coefList has already been re-pointed at the new servers,
  // but _morphParams and _sentry still refer to the old coefficient objects.
  // Re-point _morphParams. The sentry can't be rebuilt yet: it tracks the parameters
  // below each coefficient, and a coefficient that is a function (e.g. a scaled nuisance)
  // may not have been redirected yet. Empty it and mark the cache dirty;
  // syncTotal() rebuilds it once the whole graph has been redirected.
  _morphParams.resize(_coefList.getSize());
  int i = 0;
  for (RooAbsArg *a : _coefList)
    _morphParams[i++] = dynamic_cast<RooAbsReal *>(a);
  _sentry.deps().removeAll();
  _sentry.setValueDirty();
  return RooAbsPdf::redirectServersHook(newServerList, mustReplaceAll, nameChange, isRecursiveStep);
}

//_____________________________________________________________________________
FastVerticalInterpHistPdf2Base::~FastVerticalInterpHistPdf2Base()
{
  // Destructor
}

void
FastVerticalInterpHistPdf2Base::initBase() const 
{
    if (_initBase) return;

    _morphParams.clear();
    for (RooAbsArg *coef : _coefList) {
        const RooAbsReal *rrv = dynamic_cast<RooAbsReal*>(coef);
        if (!rrv) {
            coutE(InputArguments) << "ERROR: VerticalInterpHistPdf::VerticalInterpHistPdf(" << GetName() << ") coefficient " << coef->GetName() << " is not of type RooAbsReal" << std::endl;
            assert(0);
        }
        _morphParams.push_back(rrv);
    }

    _sentry.addVars(_coefList);
    _sentry.setValueDirty(); 
    _initBase = true;
}

FastVerticalInterpHistPdf2::FastVerticalInterpHistPdf2(const char *name, const char *title, const RooRealVar &x, const TList & funcList, const RooArgList& coefList, Double_t smoothRegion, Int_t smoothAlgo) :
    FastVerticalInterpHistPdf2Base(name,title,x,funcList,coefList,smoothRegion,smoothAlgo),
    _x("x","Independent variable",this,const_cast<RooRealVar&>(x)),
    _cache(), _cacheNominal(), _cacheNominalLog()
{
    initBase();
    initNominal(funcList.At(0));
    _morphs.resize(coefList.getSize());
    for (int i = 0, n = coefList.getSize(); i < n; ++i) {
        initComponent(i, funcList.At(2*i+1), funcList.At(2*i+2));
    }
}

namespace {

RooArgSet createRooArgSet(RooAbsArg const& arg1, RooAbsArg const& arg2) {
    RooArgSet out;
    out.add(arg1);
    out.add(arg2);
    return out;
}

} // namespace

FastVerticalInterpHistPdf2D2::FastVerticalInterpHistPdf2D2(const char *name, const char *title, const RooRealVar &x, const RooRealVar &y, bool conditional, const TList & funcList, const RooArgList& coefList, Double_t smoothRegion, Int_t smoothAlgo) :
    FastVerticalInterpHistPdf2Base(name,title,createRooArgSet(x, y),funcList,coefList,smoothRegion,smoothAlgo),
    _x("x","Independent variable",this,const_cast<RooRealVar&>(x)),
    _y("y","Independent variable",this,const_cast<RooRealVar&>(y)),
    _conditional(conditional),
    _cache(), _cacheNominal(), _cacheNominalLog()
{
    initBase();
    initNominal(funcList.At(0));
    _morphs.resize(coefList.getSize());
    for (int i = 0, n = coefList.getSize(); i < n; ++i) {
        initComponent(i, funcList.At(2*i+1), funcList.At(2*i+2));
    }
}



FastVerticalInterpHistPdf2::FastVerticalInterpHistPdf2(const FastVerticalInterpHistPdf& other, const char* name) :
    FastVerticalInterpHistPdf2Base(other,name),
    _x("x",this,other._x),
    _cache(), _cacheNominal(), _cacheNominalLog()
{
    initBase();
    other.getVal(_x.arg());
    _morphs = other._morphs;
    _cache = other._cache;
    _cacheNominal = other._cacheNominal;
    _cacheNominalLog = other._cacheNominalLog;
}


FastVerticalInterpHistPdf2D2::FastVerticalInterpHistPdf2D2(const FastVerticalInterpHistPdf2D& other, const char* name) :
    FastVerticalInterpHistPdf2Base(other,name),
    _x("x",this,other._x),
    _y("y",this,other._y),
    _conditional(other._conditional),
    _cache(), _cacheNominal(), _cacheNominalLog()
{
    initBase();
    RooArgSet normSet;
    normSet.add(_x.arg());
    normSet.add(_y.arg());
    other.getVal(normSet);
    _morphs = other._morphs;
    _cache = other._cache;
    _cacheNominal = other._cacheNominal;
    _cacheNominalLog = other._cacheNominalLog;
}



//_____________________________________________________________________________
Double_t FastVerticalInterpHistPdf2::evaluate() const 
{
  if (!_initBase) initBase();
  if (_cache.size() == 0) _cache = _cacheNominal; // _cache is not persisted
  if (!_sentry.good()) syncTotal();
  return _cache.GetAt(_x);
}
Double_t FastVerticalInterpHistPdf2D2::evaluate() const 
{
  if (!_initBase) initBase();
  if (_cache.size() == 0) _cache = _cacheNominal; // _cache is not persisted
  if (!_sentry.good()) syncTotal();
  return _cache.GetAt(_x,_y);
}


void FastVerticalInterpHistPdf2::setActiveBins(unsigned int bins) {
  assert(bins <= _cacheNominal.fullsize());
  if (_cache.size() == 0) _cache = _cacheNominal; // _cache is not persisted
  _cache.CropUnderflows(1e-9,false);        // set all bins, also the non-active ones
  _cacheNominal.CropUnderflows(1e-9,false); // set all bins, also the non-active ones
  _cache.SetActiveSize(bins);
  _cacheNominal.SetActiveSize(bins);
  _cacheNominalLog.SetActiveSize(bins);
  for (Morph & m : _morphs) {
    m.sum.SetActiveSize(bins);
    m.diff.SetActiveSize(bins);
  }
  //printf("Setting the number of active bins to be %d/%d for %s\n", bins, _cacheNominal.fullsize(), GetName());
}

void FastVerticalInterpHistPdf2::keepInputScale() {
  assert(_smoothAlgo >= 0 && _inputNominal.size() > 0 && _inputMorphs.size() == _morphs.size());
  _cacheNominal = _inputNominal;
  for (unsigned i = 0; i < _morphs.size(); ++i) {
    FastHisto hi = _inputMorphs[i].first, lo = _inputMorphs[i].second;
    initMorph(_morphs[i], _cacheNominal, lo, hi);
  }
  _cache = _cacheNominal;
  _sentry.setValueDirty();
}

void FastVerticalInterpHistPdf2::initNominal(TObject *templ) {
    TH1 *hist = dynamic_cast<TH1*>(templ);
    if (hist) {
        _cacheNominal = FastHisto(*hist);
        _inputNominal = _cacheNominal;
    } else {
        RooAbsPdf *pdf = dynamic_cast<RooAbsPdf *>(templ);
        const RooRealVar &x = dynamic_cast<const RooRealVar &>(_x.arg());
        std::unique_ptr<TH1> hist{pdf->createHistogram("", x, RooFit::Scaling(false))};
        hist->SetDirectory(0); 
        _cacheNominal = FastHisto(*hist);
    }
    _cacheNominal.Normalize();
    //printf("Normalized nominal templated: \n");  _cacheNominal.Dump(); 
    if (_smoothAlgo < 0) {
        _cacheNominalLog = _cacheNominal;
        _cacheNominalLog.Log();
    }
    _cache = _cacheNominal;
}

void FastVerticalInterpHistPdf2D2::initNominal(TObject *templ) {
    if (TH2 *templHist = dynamic_cast<TH2*>(templ)) {
        _cacheNominal = FastHisto2D(*templHist, _conditional);
    } else {
        RooAbsPdf *pdf = dynamic_cast<RooAbsPdf *>(templ);
        const RooRealVar &x = dynamic_cast<const RooRealVar &>(_x.arg());
        const RooRealVar &y = dynamic_cast<const RooRealVar &>(_y.arg());
        const RooCmdArg &cond = _conditional ? RooFit::ConditionalObservables(RooArgSet(x)) : RooCmdArg::none();
        std::unique_ptr<TH1> hist{pdf->createHistogram("", x, RooFit::YVar(y), cond, RooFit::Scaling(false))};
        hist->SetDirectory(0); 
        _cacheNominal = FastHisto2D(dynamic_cast<TH2&>(*hist), _conditional);
    }
    if (_conditional) _cacheNominal.NormalizeXSlices(); 
    else              _cacheNominal.Normalize(); 
    if (_smoothAlgo < 0) {
        _cacheNominalLog = _cacheNominal;
        _cacheNominalLog.Log();
    }
    _cache = _cacheNominal;
}


void FastVerticalInterpHistPdf2::initComponent(int dim, TObject *thi, TObject *tlo) {
    FastHisto hi, lo; 
    TH1 *histHi = dynamic_cast<TH1*>(thi);
    TH1 *histLo = dynamic_cast<TH1*>(tlo);
    if (histHi && histLo) {
        hi = *histHi; lo = *histLo; 
        if (_inputMorphs.size() < _morphs.size()) _inputMorphs.resize(_morphs.size());
        _inputMorphs[dim] = {hi, lo};
    } else {
        RooAbsPdf *pdfHi = dynamic_cast<RooAbsPdf *>(thi);
        RooAbsPdf *pdfLo = dynamic_cast<RooAbsPdf *>(tlo);
        const RooRealVar &x = dynamic_cast<const RooRealVar &>(_x.arg());
        histHi = pdfHi->createHistogram("", x, RooFit::Scaling(false));
        histHi->SetDirectory(nullptr);
        histLo = pdfLo->createHistogram("", x, RooFit::Scaling(false));
        histLo->SetDirectory(nullptr);
        hi = *histHi; lo = *histLo; 
        delete histHi; delete histLo; 
    }
    //printf("Un-normalized templates for dimension %d: \n", dim);  hi.Dump(); lo.Dump();
    hi.Normalize(); lo.Normalize();
    //printf("Normalized templates for dimension %d: \n", dim);  hi.Dump(); lo.Dump();
    initMorph(_morphs[dim], _cacheNominal, lo, hi);
}
void FastVerticalInterpHistPdf2D2::initComponent(int dim, TObject *thi, TObject *tlo) {
    FastHisto2D hi, lo; 
    TH2 *histHi = dynamic_cast<TH2*>(thi);
    TH2 *histLo = dynamic_cast<TH2*>(tlo);
    if (histHi && histLo) {
        hi = FastHisto2D(*histHi,_conditional); 
        lo = FastHisto2D(*histLo,_conditional); 
    } else {
        RooAbsPdf *pdfHi = dynamic_cast<RooAbsPdf *>(thi);
        RooAbsPdf *pdfLo = dynamic_cast<RooAbsPdf *>(tlo);
        const RooRealVar &x = dynamic_cast<const RooRealVar &>(_x.arg());
        const RooRealVar &y = dynamic_cast<const RooRealVar &>(_y.arg());
        const RooCmdArg &cond = _conditional ? RooFit::ConditionalObservables(RooArgSet(x)) : RooCmdArg::none();
        histHi = dynamic_cast<TH2 *>(pdfHi->createHistogram("", x, RooFit::YVar(y), cond, RooFit::Scaling(false)));
        histHi->SetDirectory(nullptr);
        histLo = dynamic_cast<TH2 *>(pdfLo->createHistogram("", x, RooFit::YVar(y), cond, RooFit::Scaling(false)));
        histLo->SetDirectory(nullptr);
        hi = FastHisto2D(*histHi,_conditional); 
        lo = FastHisto2D(*histLo,_conditional); 
        delete histHi; delete histLo; 
    }
    //printf("Un-normalized templates for dimension %d: \n", dim);  hi.Dump(); lo.Dump();
    if (_conditional) {
        hi.NormalizeXSlices(); lo.NormalizeXSlices();
    } else {
        hi.Normalize(); lo.Normalize();
    }
    //printf("Normalized templates for dimension %d: \n", dim);  hi.Dump(); lo.Dump();
    initMorph(_morphs[dim], _cacheNominal, lo, hi);
}



void FastVerticalInterpHistPdf2Base::initMorph(Morph &out, const FastTemplate &nominal, FastTemplate &lo, FastTemplate &hi) const {
    out.sum.Resize(hi.size());
    out.diff.Resize(hi.size());
    if (_smoothAlgo < 0)  {
        hi.LogRatio(nominal); lo.LogRatio(nominal);
        //printf("Log-ratios for dimension %d: \n", dim);  hi.Dump(); lo.Dump();
    } else {
        hi.Subtract(nominal); lo.Subtract(nominal);
        //printf("Differences for dimension %d: \n", dim);  hi.Dump(); lo.Dump();
    }
    FastTemplate::SumDiff(hi, lo, out.sum, out.diff);
    //printf("Sum and diff for dimension %d: \n", dim);  out.sum.Dump(); out.diff.Dump();
}




void FastVerticalInterpHistPdf2Base::syncTotal(FastTemplate &cache, const FastTemplate &cacheNominal, const FastTemplate &cacheNominalLog) const {
    /* === how the algorithm works, in theory ===
     * let  dhi = h_hi - h_nominal
     *      dlo = h_lo - h_nominal
     * and x be the morphing parameter
     * we define alpha = x * 0.5 * ((dhi-dlo) + (dhi+dlo)*smoothStepFunc(x));
     * which satisfies:
     *     alpha(0) = 0
     *     alpha(+1) = dhi 
     *     alpha(-1) = dlo
     *     alpha(x >= +1) = |x|*dhi
     *     alpha(x <= -1) = |x|*dlo
     *     alpha is continuous and has continuous first and second derivative, as smoothStepFunc has them
     * === and in practice ===
     * we already have computed the histogram for diff=(dhi-dlo) and sum=(dhi+dlo)
     * so we just do template += (0.5 * x) * (diff + smoothStepFunc(x) * sum)
     * ========================================== */

    // emptied by redirectServersHook()
    if (_sentry.empty())
      _sentry.addVars(_coefList);

    // start from nominal
    cache.CopyValues(_smoothAlgo < 0 ? cacheNominalLog : cacheNominal);
    //printf("Cache initialized to nominal template: \n");  cacheNominal.Dump();

    // apply all morphs one by one
    for (int i = 0, ndim = _coefList.getSize(); i < ndim; ++i) {
        double x = _morphParams[i]->getVal();
        double a = 0.5*x, b = smoothStepFunc(x);
        cache.Meld(_morphs[i].diff, _morphs[i].sum, a, b);    
        //printf("Merged transformation for dimension %d, x = %+5.3f, step = %.3f: \n", i, x, b);  cache.Dump();
    }

    // if necessary go back to linear scale
    if (_smoothAlgo < 0) {
        cache.Exp();
        //printf("Done exponential transformation\n");  cache.Dump();
    } else {
        cache.CropUnderflows();
    }
    
    // mark as done
    _sentry.reset();
}

void FastVerticalInterpHistPdf2::syncTotal() const {
    FastVerticalInterpHistPdf2Base::syncTotal(_cache, _cacheNominal, _cacheNominalLog);

    // normalize the result
    _cache.Normalize(); 
    //printf("Normalized result\n");  _cache.Dump();
}

void FastVerticalInterpHistPdf2D2::syncTotal() const {
    FastVerticalInterpHistPdf2Base::syncTotal(_cache, _cacheNominal, _cacheNominalLog);

    // normalize the result
    if (_conditional) _cache.NormalizeXSlices(); 
    else              _cache.Normalize(); 
    //printf("Normalized result\n");  _cache.Dump();
}

Int_t FastVerticalInterpHistPdf2D2::getMaxVal(const RooArgSet& vars) const {
    //static int ncalls = 0;
    //if (++ncalls < 100) {
    //    std::cout << "Called getMaxVal(" << GetName() << "), x  = " << _x.arg().GetName() << ", y = " << _y.arg().GetName() << ", conditional " << _conditional << std::endl;
    //    vars.Print("V");
    //}
    switch (vars.getSize()) {
        case 1:
            if (vars.contains(_x.arg())) return 1; 
            if (vars.contains(_y.arg())) return 2; 
            break;
        case 2:
            if (vars.contains(_x.arg()) && vars.contains(_y.arg())) {
                return 3;
            }
            break;
    }
    return 0;
}

Double_t FastVerticalInterpHistPdf2D2::maxVal(int code) const {
    if (!_initBase) initBase();
    if (_cache.size() == 0) _cache = _cacheNominal;
    if (!_sentry.good()) syncTotal();
    switch (code) {
        case 1:
            return _cache.GetMaxOnX(_y);
        case 2:
            return _cache.GetMaxOnY(_x);
        case 3:
            return _cache.GetMaxOnXY();
    }
    coutE(InputArguments) << "FastVerticalInterpHistPdf2D2::maxVal(" << GetName() 
			  << ") unsupported integration code " << code << "\n" << std::endl;
    assert(0);

    return 0.0;
}

FastVerticalInterpHistPdf2V::FastVerticalInterpHistPdf2V(const FastVerticalInterpHistPdf2 &hpdf, const RooAbsData &data, bool includeZeroWeights) :
    hpdf_(hpdf)
{
    // check init
    if (!hpdf._initBase) hpdf.initBase();
    if (hpdf._cache.size() == 0) hpdf._cache = hpdf._cacheNominal;
    if (!hpdf._sentry.good()) hpdf.syncTotal();
    // find bins
    std::vector<int> bins;
    RooArgSet obs(hpdf._x.arg());
    const RooRealVar &x = static_cast<const RooRealVar &>(*obs.first());
    bool aligned = true;
    for (int i = 0, n = data.numEntries(); i < n; ++i) {
        obs = *data.get(i);
        if (data.weight() == 0 && !includeZeroWeights) continue;
        int idx = hpdf._cache.FindBin(x.getVal());
        if (!bins.empty() && idx != bins.back() + 1) aligned = false;
        bins.push_back(idx);
    }
    if (bins.empty()) {
        // nothing to do.
    } else if (aligned) {
        begin_ = bins.front();
        end_   = bins.back()+1;
        //std::cout << "Created FastVerticalInterpHistPdf2V from " << hpdf.GetName() << ", aligned, " << (end_-begin_) << " bins." << std::endl;
    } else {
        nbins_ = bins.size();
        bins_.swap(bins);
        blocks_.clear();
        int start = bins_[0], istart = 0;
        for (int i = 1, n = bins_.size(); i < n; ++i) {
            if (bins_[i] != bins_[i-1]+1) { 
                blocks_.push_back(Block(istart,start,bins_[i-1]+1));
                start = bins_[i];
                istart = i;
            }
        }
        blocks_.push_back(Block(istart,start,bins_.back()+1));
        if (blocks_.size() < 4*bins_.size()) {
            //std::cout << "Created FastVerticalInterpHistPdf2V from " << hpdf.GetName() << ", block-aligned, " << bins_.size() << " bins, " <<  blocks_.size() << " blocks." << std::endl;
            bins_.clear();
        } else {
            //std::cout << "Created FastVerticalInterpHistPdf2V from " << hpdf.GetName() << ", non-aligned, " << bins_.size() << " bins, " <<  blocks_.size() << " blocks." << std::endl;
            blocks_.clear();
        }
    }
}

void FastVerticalInterpHistPdf2V::fill(std::vector<Double_t> &out) const 
{
    if (!hpdf_._sentry.good()) hpdf_.syncTotal();
    if (begin_ != end_) {
        out.resize(end_-begin_);
        std::copy(& hpdf_._cache.GetBinContent(begin_), (&hpdf_._cache.GetBinContent(end_-1))+1, out.begin());
    } else if (!blocks_.empty()) {
        out.resize(nbins_);
        for (auto b : blocks_) std::copy(& hpdf_._cache.GetBinContent(b.begin), (&hpdf_._cache.GetBinContent(b.end-1))+1, out.begin()+b.index);
    } else {
        out.resize(bins_.size());
        for (int i = 0, n = bins_.size(); i < n; ++i) {
          // if ((int)hpdf_._cache.GetNbinsX()>bins_[i]) out[i] = hpdf_._cache.GetBinContent(bins_[i]);
          //   else out[i] = 0;
            out[i] = hpdf_._cache.GetBinContent(bins_[i]);
        }
    }
}


#include <set>

#include "RooFitHS3/RooJSONFactoryWSTool.h"
#include "RooFitHS3/JSONIO.h"
#include "RooAddPdf.h"
#include "RooConstVar.h"
#include "RooRealVar.h"
#include "RooProduct.h"
#include "../interface/ProcessNormalization.h"
#include "../interface/AsymPow.h"
#include "../interface/CombineHS3Channel.h"
#include <charconv>
#include <map>
#include <string>
#include <vector>

using RooFit::Detail::JSONNode;


namespace {

/// Kept byte-compatible with the copy in JSONFactories_Combine.cxx: the fallback branch must also
/// write "parameter", because the importer below reads it unconditionally via parse_double().
// void exportOtherFactorModifiers(RooJSONFactoryWSTool *tool, JSONNode &mods, RooAbsReal const *factor) {
//   auto &m = mods.append_child().set_map();
//   m["name"] << factor->GetName();
//   m["type"] << "normfactor";
//   if (auto const *rcv = dynamic_cast<RooConstVar const *>(factor)) {
//     m["parameter"] << rcv->getVal();
//   } else {
//     m["parameter"] << factor->GetName();
//     tool->queueExport(*factor);
//   }
// }
void exportOtherFactorModifiers(RooJSONFactoryWSTool* tool, JSONNode& mods, RooAbsReal const* factor) {
  if (auto* rcv = dynamic_cast<RooConstVar const*>(factor)) {
    auto& m = mods.append_child().set_map();
    m["name"] << rcv->GetName();
    m["parameter"] << rcv->getVal();
    m["type"] << "normfactor";
  } else if (auto* rrv = dynamic_cast<RooRealVar const*>(factor)) {
    auto& m = mods.append_child().set_map();
    m["name"] << rrv->GetName();
    m["parameter"] << rrv->GetName();
    m["type"] << "normfactor";
    tool->queueExport(*rrv);
  } else if (auto* prod = dynamic_cast<RooProduct const*>(factor)) {
    for (auto* comp : prod->realComponents()) {
      exportOtherFactorModifiers(tool, mods, static_cast<RooAbsReal*>(comp));
    }
  } else {
    // handling other (e.g. RooAddition)
    auto& m = mods.append_child().set_map();
    m["name"] << factor->GetName();
    m["type"] << "custom";
    tool->queueExport(*factor);
  }
}


bool parse_double(const std::string& input, double& out)
{
    const char* begin = input.data();
    const char* end   = input.data() + input.size();

    double tmp;
    auto [ptr, ec] = std::from_chars(begin, end, tmp);

    // Successful conversion requires:
    // 1) No error
    // 2) Entire string was consumed
    if((ec == std::errc() && ptr == end)){
      out = tmp;
      return true;
    }
    return false;
}

// Helper: try to pick a reasonable process name.
static std::string cms_fast_vertinterp_hist_pdf_process_name(const FastVerticalInterpHistPdf2 * pdf, unsigned ip)
{
  
  if (pdf && pdf->stringAttributes().count("combine.process")) {
    return pdf->getStringAttribute("combine.process");
  }
  
  if(pdf){
    return pdf->GetName();
  }
  
  return "proc_"+std::to_string(ip);
}

/// Helper: read an array of doubles
static std::vector<double> readDoubleArray(RooFit::Detail::JSONNode const &arr, std::string const &what)
{
   std::vector<double> out;
   out.reserve(arr.num_children());

   for(const auto& c:arr.children()){
     out.push_back(c.val_double());
   }
   return out;
}

static std::unique_ptr<TH1D> readTH1D(RooFit::Detail::JSONNode const &arr, RooRealVar x, std::string hname)
{
    std::vector<double> contents = readDoubleArray(arr, hname + ".data.contents");
    
    // if (static_cast<int>(contents.size()) != x.numBins()) throw std::runtime_error("Sum of FastVerticalInterpHistPdf2 importer: sample '" + hname + "' contents size != nbins");
    // data.errors can't be used with FastVerticalInterpHistPdf2
    // Avoid registering with gDirectory: these histograms are owned by the
    // returned unique_ptr, and repeated calls with the same hname would
    // otherwise trigger ROOT's "Replacing existing TH1" warnings.
    bool oldAddDirStatus = TH1::AddDirectoryStatus();
    TH1::AddDirectory(false);
    auto h = std::make_unique<TH1D>(hname.c_str(), hname.c_str(), x.numBins(), x.getMin(), x.getMax());
    TH1::AddDirectory(oldAddDirStatus);
    for(int ib=1; ib<=x.numBins();++ib){
        h->SetBinContent(ib, contents[ib -1]);
    }
    return h;
}



inline bool isSingleBinCountingDist(RooFit::Detail::JSONNode const &elem)
{
    auto const *axes = elem.find("axes");
    if (!axes || axes->num_children() != 1) return false;
    for (auto const &ax : axes->children()) {
        if (ax.has_child("edges")) {
            if (ax["edges"].num_children() != 2) return false; // two edges == one bin
        } else {
            auto const *nb = ax.find("nbins");
            if (!nb || nb->val_int() != 1) return false;
            // the count axis n_obs_bin<b> is unbounded above; a 1-bin shape channel is not
            auto const *mx = ax.find("max");
            if (mx && !mx->is_null()) return false;
        }
    }

    auto const *samples = elem.find("samples");
    if (!samples || samples->num_children() == 0) return false;
    for (auto const &s : samples->children()) {
        auto const *data = s.find("data");
        if (!data || !data->has_child("contents") || (*data)["contents"].num_children() != 1) return false;
        if (auto const *mods = s.find("modifiers")) {
            for (auto const &m : mods->children()) {
                std::string const mtype = m["type"].val();
                if (mtype != "normsys" && mtype != "normfactor" && mtype != "custom") return false;
            }
        }
    }
    return true;
}

inline bool approxSymmetricKappas(double kLo, double kHi, double absLogTol = 1e-10, double relLogTol = 1e-10) {
// kappas must be positive and finite
if (!(kLo > 0.0) || !(kHi > 0.0))
    return false;
if (!std::isfinite(kLo) || !std::isfinite(kHi))
    return false;

const double a = std::log(kLo);
const double b = std::log(kHi);

// symmetric if a ≈ -b  <=>  (a + b) ≈ 0
const double diff = std::abs(a + b);
const double scale = std::max(std::abs(a), std::abs(b));  // 0 if both ~1
return diff <= std::max(absLogTol, relLogTol * scale);
}

/// Helper: ensure/lookup a parameter (RooRealVar) used by normfactor modifiers
static RooRealVar &getOrMakeParameter(RooJSONFactoryWSTool *tool, std::string const &parName,
                                     double init = 1.0, double lo = 0.0, double hi = 10.0)
{
   if (auto *arg = tool->workspace()->arg(parName.c_str())) {
      auto *rrv = dynamic_cast<RooRealVar *>(arg);
      if (!rrv)
         throw std::runtime_error("histfactory_dist importer: parameter '" + parName + "' exists but is not RooRealVar");
      return *rrv;
   }
   auto *rrv = new RooRealVar(parName.c_str(), parName.c_str(), init, lo, hi);
   tool->workspace()->import(*rrv, RooFit::RecycleConflictNodes());
   return *dynamic_cast<RooRealVar *>(tool->workspace()->arg(parName.c_str()));
}

/// Per-export state threaded through the modifier emitters below.
struct HistFactoryExportCtx {
   RooArgSet observables;                                //!< channel observables, for constraint lookup
   RooAbsArg const *channel = nullptr;                   //!< the exported channel pdf
   std::map<std::string, std::string> constraintCache;   //!< theta name -> constraint pdf name ("" = none)
   std::map<std::string, std::string> sampleConstraints; //!< parameter -> constraint name, reset per sample
   std::string sampleName;
};


// DECISIONS.md 2026-11-11 item 4a: an HS3 histosys/normsys "parameter" is the name of a scalar free
// parameter (/spec/docs/chapters/2.1.1_fundamental_distributions.md, histfactory_dist). A coefficient
// that is not a plain RooRealVar (e.g. RooProduct(alpha, c)) has no exact representation there, so
// the export stops instead of writing the compound node's name. Mirrored in VerticalInterpHistPdf.cc,
// CMSHistSum.cc and JSONFactories_Combine.cxx.
static void requirePlainModifierParameter(RooAbsArg const &par, std::string const &pdfName,
                                          std::string const &sampleName, const char *modType)
{
   if (dynamic_cast<RooRealVar const *>(&par)) return;
   RooJSONFactoryWSTool::error(std::string("HS3 export of pdf '") + pdfName + "', sample '" + sampleName + "': " +
                               modType + " coefficient '" + par.GetName() + "' is a " + par.ClassName() +
                               ", not a plain RooRealVar; an HS3 modifier \"parameter\" must be a scalar free "
                               "parameter (see OPEN_ISSUES.md, scaled normsys/histosys coefficients).");
}

std::string resolveConstraintPdfName(RooJSONFactoryWSTool *tool, HistFactoryExportCtx &ctx, RooAbsArg const &theta)
{
   const std::string thetaName(theta.GetName());
   auto cached = ctx.constraintCache.find(thetaName);
   if (cached != ctx.constraintCache.end()) return cached->second;

   RooWorkspace *ws = tool->workspace();
   RooAbsPdf *constraint = nullptr;

   // Fast path: ShapeTools.py names every constraint pdf "<theta>_Pdf".
   if (auto *byName = ws->pdf((thetaName + "_Pdf").c_str())) {
      if (byName->dependsOn(theta)) constraint = byName;
   }

   // Fallback: the same structural heuristic Combine.cc uses to reattach extraConstraints on JSON
   // import -- a pdf that depends on theta but on none of the observables.
   if (!constraint) {
      for (auto *arg : ws->allPdfs()) {
         auto *pdf = dynamic_cast<RooAbsPdf *>(arg);
         if (!pdf || !pdf->dependsOn(theta)) continue;
         if (pdf->dependsOn(ctx.observables)) continue;
         constraint = pdf;
         break;
      }
   }

   std::string name;
   if (constraint) {
      // Named only if no enclosing product applies it already (CombineHS3Channel.h).
      if (!ctx.channel || !CombineHS3::constraintAppliedOutside(*ctx.channel, *constraint))
         name = constraint->GetName();
      // The referenced name has to exist in the output, and this exporter does not
      // autoExportDependants.
      tool->queueExport(*constraint);
   }
   ctx.constraintCache[thetaName] = name;
   return name;
}


void registerConstraint(HistFactoryExportCtx &ctx, std::string const &param, std::string const &constraint)
{
   auto res = ctx.sampleConstraints.emplace(param, constraint);
   if (!res.second && res.first->second != constraint) {
      RooJSONFactoryWSTool::error("SumOfFastVerticalInterpHistPdf2: sample '" + ctx.sampleName + "': parameter '" +
                                  param + "' is referenced by modifiers with inconsistent constraints ('" +
                                  res.first->second + "' vs '" + constraint +
                                  "'); refusing to emit inconsistent output.");
   }
}

void exportNormSys(RooJSONFactoryWSTool *tool, HistFactoryExportCtx &ctx, JSONNode &mods, RooAbsArg const &theta,
                   double kappaLo, double kappaHi)
{
   requirePlainModifierParameter(theta, ctx.channel ? ctx.channel->GetName() : "", ctx.sampleName, "normsys");
   const std::string constraint = resolveConstraintPdfName(tool, ctx, theta);
   registerConstraint(ctx, theta.GetName(), constraint);

   auto &m = mods.append_child().set_map();
   m["name"] << theta.GetName();
   m["parameter"] << theta.GetName();
   m["type"] << "normsys";
   if (!constraint.empty()) m["constraint"] << constraint;
   auto &data = m["data"].set_map();
   data["lo"] << kappaLo;
   data["hi"] << kappaHi;
   tool->queueExport(theta);
}

/// The pieces of a RooAddPdf coefficient this exporter knows how to write.
struct CoefficientParts {
   ProcessNormalization const *pn = nullptr;     //!< at most one, and optional -- see below
   std::vector<AsymPow const *> asymPows;        //!< shape-systematic rate terms (ShapeTools' systeff_*)
   std::vector<RooAbsReal const *> plainFactors; //!< bare RooRealVar / RooConstVar factors
   RooAbsArg const *customCoeff = nullptr;       //!< bare coefficient of an unrecognised type
};


bool decomposeCoefficient(RooAbsArg *coeff, CoefficientParts &out, std::string &err)
{
   auto classifyProductFactor = [&out, &err](RooAbsArg const *factor) {
      if (auto const *pn = dynamic_cast<ProcessNormalization const *>(factor)) {
         if (out.pn) {
            err = "more than one ProcessNormalization ('" + std::string(out.pn->GetName()) + "' and '" +
                  factor->GetName() + "')";
            return false;
         }
         out.pn = pn;
         return true;
      }
      if (auto const *ap = dynamic_cast<AsymPow const *>(factor)) {
         out.asymPows.push_back(ap);
         return true;
      }
      if (dynamic_cast<RooRealVar const *>(factor) || dynamic_cast<RooConstVar const *>(factor)) {
         out.plainFactors.push_back(static_cast<RooAbsReal const *>(factor));
         return true;
      }
      err = "component '" + std::string(factor->GetName()) + "' of type " + factor->ClassName() +
            ", which is neither a ProcessNormalization nor an AsymPow nor a plain variable";
      return false;
   };

   if (auto *prod = dynamic_cast<RooProduct *>(coeff)) {
      for (auto *comp : prod->components()) {
         if (!classifyProductFactor(comp)) return false;
      }
      return true;
   }

   if (auto const *pn = dynamic_cast<ProcessNormalization const *>(coeff)) {
      out.pn = pn;
   } else if (dynamic_cast<RooRealVar const *>(coeff) || dynamic_cast<RooConstVar const *>(coeff)) {
      out.plainFactors.push_back(static_cast<RooAbsReal const *>(coeff));
   } else {
      out.customCoeff = coeff;
   }
   return true;
}

// Number of template bins to export: the smallest active size. text2workspace (ShapeTools.py)
// calls setActiveBins() on morphing samples whose observable has fewer bins than their templates
// (part4: 31-bin templates, observables with 1 and 18 bins); the active size is persisted, and
// FastVerticalInterpHistPdf2 crops (to 1e-9) and normalizes over its active bins only. Samples
// without morphs keep all bins active, so their extra bins do take part in the normalization;
// the exporter writes what they evaluate to instead (see croppedHead). A morphing sample with
// more active bins than that has a parameter-dependent normalization over bins outside the axis,
// which histfactory_dist cannot express, so it is declined.
static int activeBins(RooArgList const &summands, std::string const &name)
{
    int n = -1;
    for (auto const *s : summands) {
        int size = static_cast<FastVerticalInterpHistPdf2 const *>(s)->cacheNominal().size();
        if (n < 0 || size < n) n = size;
    }
    for (auto const *s : summands) {
        auto const &pdf = *static_cast<FastVerticalInterpHistPdf2 const *>(s);
        if (!pdf.morphs().empty() && int(pdf.cacheNominal().size()) > n) {
            RooJSONFactoryWSTool::error("SumOfFastVerticalInterpHistPdf2 '" + name + "': morphing sample '" +
                                        pdf.GetName() + "' has more active bins than the " + std::to_string(n) +
                                        " shared by all samples.");
        }
    }
    return n;
}

// What an unmorphed FastVerticalInterpHistPdf2 evaluates to in its first nBins bins (syncTotal:
// crop to 1e-9 and normalize over all active bins), and the sum of those values. The sum is below
// 1 when active bins lie beyond nBins; the reimported sample is normalized over nBins only, so the
// exporter moves the sum into the sample's yield.
static std::vector<double> croppedHead(FastHisto const &nominal, int nBins, double &headSum)
{
    double total = 0.;
    for (unsigned ib = 0; ib < nominal.size(); ++ib) total += std::max(nominal[ib], 1e-9) * nominal.GetWidth(ib);
    std::vector<double> out(nBins);
    headSum = 0.;
    for (int ib = 0; ib < nBins; ++ib) {
        out[ib] = std::max(nominal[ib], 1e-9) / total;
        headSum += out[ib] * nominal.GetWidth(ib);
    }
    return out;
}

// Sum of a template's first n bins, in the same order wherever it is computed, so that the
// exporter's 1/S and the importer's check of it see the same S.
static double sampleSum(double const *values, int n)
{
    double sum = 0.;
    for (int i = 0; i < n; ++i) sum += values[i];
    return sum;
}

bool tryExportHistFactory(RooJSONFactoryWSTool *tool, const RooAddPdf *sum, JSONNode &elem){
    auto summands = sum->pdfList();
    const unsigned nProcs = summands.getSize();
    if(nProcs==0){
        RooJSONFactoryWSTool::warning("SumOfFastVerticalInterpHistPdf2 '" + std::string(sum->GetName()) + "': no Processes found!");
        return false;
    } 

    std::set<RooRealVar const *> observables;
    for(auto summand : summands){
        auto const *hpdf = dynamic_cast<FastVerticalInterpHistPdf2 const *>(summand);
        // This exports RooAddPdfs of FastVerticalInterpHistPdf2, so if anything else is present, exit here.
        if(!hpdf) {
            RooJSONFactoryWSTool::warning("SumOfFastVerticalInterpHistPdf2 '" + std::string(sum->GetName()) + "': summand was something other than FastVerticalInterpHistPdf2!");
            return false;
        }
        observables.insert(&hpdf->x());
    }
    if(observables.size() != 1){
        RooJSONFactoryWSTool::error("SumOfFastVerticalInterpHistPdf2 '" + std::string(sum->GetName()) +
                                     "': summands do not share a common observable.");
    }

    auto const *x  =  dynamic_cast<RooRealVar const *>(*observables.begin());
    if (!x) {
        RooJSONFactoryWSTool::error("SumOfFastVerticalInterpHistPdf2 '" + std::string(sum->GetName()) +
                                    "': shared observable is not a RooRealVar; cannot export axis metadata.");
    }

    // Decline pass: every coefficient is decomposed before a single byte is written into elem, so
    // that a decline leaves neither a half-filled node nor queued servers behind. The same contract
    // is documented for tryExportCountingHistFactory in JSONFactories_Combine.cxx.
    std::vector<CoefficientParts> coefParts(nProcs);
    for (unsigned ip = 0; ip < nProcs; ++ip) {
        auto *coeff = sum->coefList().at(ip);
        if (!coeff) continue;
        std::string err;
        if (!decomposeCoefficient(coeff, coefParts[ip], err)) {
            RooJSONFactoryWSTool::warning("SumOfFastVerticalInterpHistPdf2 '" + std::string(sum->GetName()) +
                                          "': coefficient '" + coeff->GetName() + "' has " + err +
                                          "; declining this export path.");
            return false;
        }
    }

    HistFactoryExportCtx ctx;
    ctx.observables.add(*x);
    ctx.channel = sum;

    auto &axes = elem["axes"].set_seq();
    auto &ax = axes.append_child().set_map();

    std::string axname(x->GetName());
    RooJSONFactoryWSTool::testValidName(axname,false);
    ax["name"] << axname;
    // min/max are written below once nBins is known -- x->getMin()/getMax() is not a reliable
    // source: CMS_TH1obs_<channel> is combine's own dummy per-bin index, and its own declared
    // range does not always already equal [0, nBins] (concretely: a real 31-bin channel whose "x"
    // reports range [0, 1]). Disagreeing with nBins here silently scales every sample's integral
    // by nBins on reimport -- see CMSHistSum.cc's tryExportHistFactory for the same fix.

    auto &samples = elem["samples"].set_seq();

    const int nBins = activeBins(summands, sum->GetName());

    for (unsigned ip = 0; ip < nProcs; ++ip) {
        auto * fvih = dynamic_cast<const FastVerticalInterpHistPdf2 *>(summands.at(ip));
        const std::string sampleName(cms_fast_vertinterp_hist_pdf_process_name(fvih, ip));
        auto &s = samples.append_child().set_map();
        s["name"] << sampleName;

        const auto nominal = fvih->cacheNominal();

        auto &dataNode = s["data"].set_map();
        double yieldScale = 1.;
        double shapeSum = 1.;
        if (int(nominal.size()) > nBins) {
            // unmorphed, with active bins beyond the axis (activeBins() declines the other case)
            auto const head = croppedHead(nominal, nBins, yieldScale);
            RooJSONFactoryWSTool::exportArray(nBins, head.data(), dataNode["contents"]);
        } else {
            // Built from histograms in this process: write the input nominal back unchanged.
            auto const &input = fvih->inputNominal();
            auto const &contents = input.fullsize() == unsigned(nBins) ? input.Values() : nominal.Values();
            RooJSONFactoryWSTool::exportArray(nBins, contents.data(), dataNode["contents"]);
            shapeSum = sampleSum(contents.data(), nBins);
        }

        auto &mods = s["modifiers"].set_seq();

        // setActiveBins crops a nominal with negative bins to 1e-9 without renormalizing it, so it
        // sums to S > 1, its morphs stay relative to the uncropped shape (hi/lo below sum to S as
        // well), and syncTotal() applies the 1e-9 floor on that scale before it normalizes. The
        // templates are written on that scale, with a literal normfactor 1/S: the histfactory_dist
        // is then exactly coefficient * (nominal + morph) / S, and the importer rebuilds the same
        // object (keepInputScale()), floor included.
        if (std::abs(shapeSum - 1.) > 1e-6) {
            auto &m = mods.append_child().set_map();
            m["name"] << sampleName + "_shape_norm";
            m["parameter"] << 1. / shapeSum;
            m["type"] << "normfactor";
        }

        ctx.sampleName = sampleName;
        ctx.sampleConstraints.clear();

        // Shape part of every nuisance in the coefList.

        for(unsigned icoeff=0; icoeff < fvih->coefList().size(); ++icoeff){
            RooAbsReal * coeff = dynamic_cast<RooAbsReal * >(fvih->coefList().at(icoeff));
            requirePlainModifierParameter(*fvih->coefList().at(icoeff), fvih->GetName(), sampleName, "histosys");
            const std::string constraint = resolveConstraintPdfName(tool, ctx, *coeff);
            registerConstraint(ctx, coeff->GetName(), constraint);
            auto &m = mods.append_child().set_map();
            m["name"] << coeff->GetName();
            m["parameter"] << coeff->GetName();
            m["type"] << "histosys";
            if (!constraint.empty()) m["constraint"] << constraint;
            auto & data = m["data"].set_map();
            FastTemplate morph_sum = fvih->morphs().at(icoeff).sum;
            FastTemplate morph_diff = fvih->morphs().at(icoeff).diff;
            FastTemplate hi(nBins), lo(nBins);
            if (fvih->smoothAlgo() < 0) {
                RooJSONFactoryWSTool::error("smoothalog <0 not implemented yet.");
            }
            // Built from histograms in this process (e.g. by the importer below): write the input
            // templates back unchanged. Reimporting them normalizes them the same way again.
            auto const &inputMorphs = fvih->inputMorphs();
            const bool haveInput = icoeff < inputMorphs.size() && inputMorphs[icoeff].first.fullsize() == unsigned(nBins);
            for (int ib = 0; haveInput && ib<nBins; ++ib){
                hi[ib] = inputMorphs[icoeff].first[ib];
                lo[ib] = inputMorphs[icoeff].second[ib];
            }
            for (int ib = 0; !haveInput && ib<nBins; ++ib){
                hi[ib] = (morph_sum[ib]+morph_diff[ib])/2.;
                lo[ib] = (morph_sum[ib]-morph_diff[ib])/2.;

                if(fvih->smoothAlgo() < 0){
                    hi[ib] = exp(hi[ib])*nominal[ib];
                    lo[ib] = exp(lo[ib])*nominal[ib];
                }else{
                    hi[ib] = hi[ib]+nominal[ib];
                    lo[ib] = lo[ib]+nominal[ib];
                }
            }
            RooJSONFactoryWSTool::exportArray(nBins, hi.Values().data(), data["hi"].set_map()["contents"]);
            RooJSONFactoryWSTool::exportArray(nBins, lo.Values().data(), data["lo"].set_map()["contents"]);
            tool->queueExport(*coeff);
        }
        // Rate part. decomposeCoefficient() already validated this in the decline pass above.
        auto const &parts = coefParts[ip];
        if (auto const *pn = parts.pn) {

            
            auto const &logKappa = pn->logKappa();
            for (int i = 0; i < static_cast<int>(logKappa.size()); ++i) {
                exportNormSys(tool, ctx, mods, pn->thetaList()[i], std::exp(-logKappa[i]), std::exp(logKappa[i]));
            }
            auto const &logAsymmKappa = pn->logAsymmKappa();
            for (int i = 0; i < static_cast<int>(logAsymmKappa.size()); ++i) {
                exportNormSys(tool, ctx, mods, pn->asymmThetaList()[i], std::exp(logAsymmKappa[i].first),
                              std::exp(logAsymmKappa[i].second));
            }

            const double nom = pn->nominalValue() * yieldScale;
            if (nom != 1.) {
                auto &m = mods.append_child().set_map();
                m["name"] << sampleName + "_norm_nominal";
                m["parameter"] << nom;
                m["type"] << "normfactor";
            }
            for (auto const *of : pn->otherFactorList()) {
                exportOtherFactorModifiers(tool, mods, static_cast<RooAbsReal const *>(of));
            }
        } else if (yieldScale != 1.) {
            auto &m = mods.append_child().set_map();
            m["name"] << sampleName + "_norm_nominal";
            m["parameter"] << yieldScale;
            m["type"] << "normfactor";
        }


        for (auto const *ap : parts.asymPows) {
            exportNormSys(tool, ctx, mods, ap->theta(), ap->kappaLow().getVal(), ap->kappaHigh().getVal());
        }

        for (auto const *pf : parts.plainFactors) {
            exportOtherFactorModifiers(tool, mods, pf);
        }

        if (parts.customCoeff) {
            auto &m = mods.append_child().set_map();
            m["name"] << parts.customCoeff->GetName();
            m["type"] << "custom";
            tool->queueExport(*parts.customCoeff);
        }
    }
    

    ax["nbins"] << nBins;
    ax["min"] << 0.0;
    ax["max"] << static_cast<double>(nBins);

    return true;
}

class FastVerticalInterpHistPdf2Streamer : public RooFit::JSONIO::Exporter {
public:

    std::string const & key() const override {
        static const std::string keystring("");
        return keystring;
    }
    bool exportObject(RooJSONFactoryWSTool *tool, const RooAbsArg *p, JSONNode &elem) const override {
        // FastVerticalInterpHistPdf2 is exported as part of histfactory_dist below.
        return true;
    }
};


class SumOfFastVerticalInterpHistPdf2Streamer_RooAddition : public RooFit::JSONIO::Exporter {
public:
    bool autoExportDependants() const override {return false;}
    std::string const & key() const override { 
        static const std::string keystring("histfactory_dist");
        return keystring;
    }

    bool exportObject(RooJSONFactoryWSTool *tool, const RooAbsArg *p, JSONNode &elem) const override {
        auto sum = static_cast<const RooAddPdf *>(p);
        // std::map<int, std::vector<RooAbsPdf>> sub_sums;
        // unsigned n_pdf = sum->pdfList().size();
        // for(unsigned ipdf=0; ipdf<n_pdf;++ipdf ){
        //     auto *sub_pdf = dynamic_cast<const FastVerticalInterpHistPdf2 *>(sum->pdfList().at(ipdf))
        //     if (!sub_pdf){}
        // }
        // TODO: split AddPdf into sub-sums with same binning
        // TODO: loop ober sub-subsums and export.
        if(sum) {
            bool retval = tryExportHistFactory(tool, sum, elem);
            if(!retval) return false;
            elem["type"] << key();
            std::cout << "exporting Sum of FastVerticalInterpHistPdf2s" << std::endl;

            return true;
        }
        return false;
    }

};

// The literal normfactor 1/S the exporter writes for a sample whose nominal sums to S != 1 (a nominal
// cropped by setActiveBins, see tryExportHistFactory), or nullptr.
RooFit::Detail::JSONNode const *shapeNormModifier(RooFit::Detail::JSONNode const &sample)
{
    auto const *mods = sample.find("modifiers");
    if (!mods) return nullptr;
    const std::string name = sample["name"].val() + "_shape_norm";
    for (auto const &m : mods->children()) {
        if (m["type"].val() == "normfactor" && m["name"].val() == name) return &m;
    }
    return nullptr;
}

// True if, for every sample, the nominal contents and every histosys hi/lo template sum to 1, or
// all to the same S with the sample's "<sample>_shape_norm" normfactor equal to 1/S. The tolerance
// only has to separate normalized shapes from templates in events; this file's exporter can be off
// by the 1e-9 crop floor in empty bins (3e-8 for part4's 31-bin templates).
bool allTemplatesNormalized(RooFit::Detail::JSONNode const &elem)
{
    auto sumOf = [](RooFit::Detail::JSONNode const &contents) {
        std::vector<double> v;
        for (auto const &c : contents.children()) v.push_back(c.val_double());
        return sampleSum(v.data(), v.size());
    };
    auto const *samples = elem.find("samples");
    if (!samples) return false;
    for (auto const &s : samples->children()) {
        auto const *contents = s.find("data", "contents");
        if (!contents) return false;
        double norm = 1.;
        if (auto const *m = shapeNormModifier(s)) {
            double v = 0.;
            if (!parse_double((*m)["parameter"].val(), v)) return false;
            norm = sumOf(*contents);
            if (std::abs((*m)["parameter"].val_double() * norm - 1.) > 1e-12) return false;
        }
        auto normalized = [&](RooFit::Detail::JSONNode const &c) { return std::abs(sumOf(c) / norm - 1.) <= 1e-6; };
        if (!normalized(*contents)) return false;
        if (auto const *mods = s.find("modifiers")) {
            for (auto const &m : mods->children()) {
                if (m["type"].val() != "histosys") continue;
                auto const *hi = m.find("data", "hi", "contents");
                auto const *lo = m.find("data", "lo", "contents");
                if (!hi || !lo || !normalized(*hi) || !normalized(*lo)) return false;
            }
        }
    }
    return true;
}

class SumOfFastVerticalInterpHistPdf2Factory_RooAddition : public RooFit::JSONIO::Importer{
public:
    bool importArg(RooJSONFactoryWSTool *tool, RooFit::Detail::JSONNode const &elem) const override
    {
        using RooFit::Detail::JSONNode;

        if (!elem.has_child("name")) return false;
        const std::string distName = elem["name"].val();

        // Single-bin counting nodes belong to the RooPoisson/RooAddition importer.
        if (isSingleBinCountingDist(elem)) return false;

        // FastVerticalInterpHistPdf2 is a normalized shape with a separate yield, so it only
        // equals the histfactory_dist if every template already sums to 1 (as this file's exporter
        // writes them). Templates in events (e.g. from CMSHistErrorPropagator) go to the CMSHistSum
        // importer, which keeps them as they are.
        if (!allTemplatesNormalized(elem)) return false;

        // Axes: we only support 1D here
        if (!elem.has_child("axes") || elem["axes"].num_children() != 1)
            throw std::runtime_error("Sum of FastVerticalInterpHistPdf2 importer: '" + distName + "' must have exactly one axis");

        RooArgSet observables = RooJSONFactoryWSTool::readAxes(elem);
        RooRealVar* x = dynamic_cast<RooRealVar*>(observables.first());

        // Ensure ONE exists (fixed at 1) in case ProcessNormalization has not a norm of its own.
        RooAbsReal* ONE = dynamic_cast<RooAbsReal*>(tool->workspace()->arg("ONE"));
        if (!ONE) {
            auto* one = new RooConstVar("ONE", "ONE", 1.0);
            tool->workspace()->import(*one, RooFit::RecycleConflictNodes());
            ONE = dynamic_cast<RooAbsReal*>(tool->workspace()->arg("ONE"));
        }

        // Samples
        if (!elem.has_child("samples") || elem["samples"].num_children() == 0)
            throw std::runtime_error("Sum of FastVerticalInterpHistPdf2  importer: '" + distName + "' has no samples");


        // structure to construct: RooAddPdf(summands=FastVerticalPdf(hist;histosys-params), coeff=ProcessNorm(normsys, normfactor))
        RooArgList summand_list;
        RooArgList coeff_list;
        for(const auto &s : elem["samples"].children()){
            RooArgList histosys_coeff;
            TList histosys_funcs;
            const std::string sampleName = s["name"].val();
            // data.contents (required)
            if (!s.has_child("data") || !s["data"].has_child("contents")) {
                throw std::runtime_error("Sum of FastVerticalInterpHistPdf2 importer: sample '" + sampleName + "' missing data.contents");
            }

            const std::string nom_hname = distName + "_" + sampleName + "_nominal";
            auto h = readTH1D(s["data"]["contents"], *x, nom_hname);
            // adding nominal template
            histosys_funcs.Add(h.release());

            RooArgList normsys_pars;
            RooArgList normfactor_pars;
            std::vector<std::pair<double, double>> normsys_vals;
            // Parameters carrying a histosys on this sample. A normsys sharing one of these names is
            // the yield half of a `shape` systematic and gets rebuilt as a standalone AsymPow below.
            std::set<std::string> histosys_par_names;
            double norm_nom = 1.;
            const bool keepScale = shapeNormModifier(s) != nullptr;

            // The exporter writes a sample's rate part as: ProcessNormalization normsys, then
            // "<sample>_norm_nominal" and the other normfactor/custom factors, then the normsys of
            // standalone AsymPows (the yield half of a `shape` systematic). A normsys that comes
            // after a factor can therefore only be such an AsymPow, and one before every factor is a
            // ProcessNormalization entry, even if its parameter also carries a histosys (text2workspace
            // may put it there). Without any factor modifier the two cannot be told apart, and the
            // parameter name alone decides, as before.
            bool sampleHasFactor = false;
            if (s.has_child("modifiers")) {
                for (const auto &m : s["modifiers"].children()) {
                    const std::string mtype = m["type"].val();
                    if ((mtype == "normfactor" && m["name"].val() != sampleName + "_shape_norm") || mtype == "custom")
                        sampleHasFactor = true;
                }
            }
            bool factorSeen = false;
            std::vector<bool> normsys_after_factor;

            if (s.has_child("modifiers")) {
                for (const auto& m: s["modifiers"].children()) {
                    const std::string mtype = m["type"].val();
                    const std::string mname = m["name"].val();
                    if (mtype == "custom" || (mtype == "normfactor" && !(keepScale && mname == sampleName + "_shape_norm")))
                        factorSeen = true;

                    if (keepScale && mtype == "normfactor" && mname == sampleName + "_shape_norm") {
                        // 1/S of a nominal kept on its own scale: the FastVerticalInterpHistPdf2
                        // normalizes itself (keepInputScale() below), so it is not part of the yield.
                    } else if (mtype == "normfactor"){
                        double numeric = 1.;
                        if(parse_double(m["parameter"].val(), numeric)){
                            // A normfactor whose "parameter" is a literal number is a plain
                            // multiplicative constant. Several can occur on one sample (the process
                            // nominal plus any RooConstVar factor), so they accumulate rather than
                            // overwrite each other. val() only has 6 significant digits, so the
                            // value itself is read with val_double().
                            norm_nom *= m["parameter"].val_double();
                        } else {
                            RooRealVar &p = getOrMakeParameter(tool, mname, 1.0, 0.0, 10.0);
                            normfactor_pars.add(p);
                        }
                    }else if (mtype == "custom") {

                        // This might be normalization factor that is given by a ProcessNormalization or RooFormulaVar
                        RooAbsReal* obj = tool->workspace()->function(mname);
                        if (!obj) {
                        throw std::runtime_error("Sum of FastVerticalInterpHistPdf2 importer: custom modifier '" + mname + "' on sample '" +
                                                sampleName +
                                                "' not yet imported, there seems to be a priority/ordering issue");
                        }
                        normfactor_pars.add(*obj);

                    } else if (mtype == "staterror") {
                        return false;
                        RooJSONFactoryWSTool::warning("SumOfFastVerticalInterpHistPdf2 importer: sample '" + sampleName + "' has a staterror modifier " + mname);
                        // throw std::runtime_error("Sum of FastVerticalInterpHistPdf2 importer: sample '" + sampleName + "' has a staterror modifier " + mname);
                    } else if ( mtype == "normsys"){

                        auto * par = m.find("parameter");
                        std::string parname(par ? par->val() : "alpha_"+mname);
                        RooRealVar &p = getOrMakeParameter(tool, parname, 0.0, -10.0, 10.0);
                        auto & data = m["data"];
                        double hi = data["hi"].val_double();
                        double lo = data["lo"].val_double();
                        normsys_pars.add(p);
                        normsys_vals.push_back(std::make_pair(lo,hi));
                        normsys_after_factor.push_back(factorSeen);

                    } else if ( mtype == "histosys" ){

                        auto * par = m.find("parameter");
                        std::string parname(par ? par->val() : "alpha_"+mname);

                        RooRealVar& p = getOrMakeParameter(tool, parname, 0.0, -10., 10.0);

                        auto &data = m["data"];
                        auto low = readTH1D(data["lo"]["contents"], *x, mname+"Low_"+sampleName);
                        auto high = readTH1D(data["hi"]["contents"], *x, mname+"High_"+sampleName);
                        // adding first hi, then lo, since FastVerticalInterpHistPdf2::FastVerticalInterpHistPdf2 dictates this order.
                        histosys_funcs.Add(high.release());
                        histosys_funcs.Add(low.release());
                        histosys_coeff.add(p);
                        histosys_par_names.insert(parname);

                    } else {
                    throw std::runtime_error("Sum of FastVerticalInterpHistPdf2 importer: modifier type '" + mtype + "' on sample '" + sampleName +
                                            "' is not supported by this Sum of FastVerticalInterpHistPdf2 importer yet");
                    }

                } // end modifiers loop
            } // end modifiers safe
            std::string summand_name = distName + "_" +sampleName; 
            FastVerticalInterpHistPdf2 * fvih = new FastVerticalInterpHistPdf2(summand_name.c_str(),summand_name.c_str(), *x, histosys_funcs, histosys_coeff);
            if (keepScale) fvih->keepInputScale();
            fvih->setStringAttribute("combine.process", sampleName.c_str());
            summand_list.add(*fvih);

            // The yield is the ProcessNormalization's own nominal value, as text2workspace.py builds
            // it; the exporter writes that back as the "<sample>_norm_nominal" normfactor.
            const std::string pnName = distName + "_processnorm_" +sampleName;
            auto * pn = new ProcessNormalization(pnName.c_str(), pnName.c_str(), norm_nom);

            // A normsys whose parameter also carries a histosys on this sample is the yield half of
            // a `shape` systematic: rebuild ShapeTools.py's standalone AsymPow for it and multiply it
            // alongside the ProcessNormalization, so the reimported graph matches what
            // text2workspace.py produces. Everything else stays an ordinary (asymm)LogNormal entry.
            //
            // The two encodings are numerically identical -- MathFuncs::asymPow(theta, kLo, kHi) is
            // exactly the asymmThetaList term inside MathFuncs::processNormalization -- so this is
            // about structural fidelity, not about the value.
            RooArgList asymPows;
            std::set<std::string> promoted;
            for(unsigned i = 0; i < normsys_pars.size(); ++i){
                auto par = dynamic_cast<RooAbsReal*>(&normsys_pars[i]);
                if (!par) RooJSONFactoryWSTool::error("Sum of FastVerticalInterpHistPdf2 importer: sample '" +
                                                      sampleName + "': normsys parameter is not a RooAbsReal");
                const std::string parname(par->GetName());

                // Promote at most one normsys per parameter; a parameter carrying both a `shape` and
                // an `lnN` line legitimately produces two, and the remainder belong in the
                // ProcessNormalization. The factors commute, so the split is faithful either way.
                const bool asymPowPosition = !sampleHasFactor || normsys_after_factor[i];
                if (asymPowPosition && histosys_par_names.count(parname) && promoted.insert(parname).second) {
                    const std::string apName = distName + "_asympow_" + sampleName + "_" + parname;
                    auto *kLo = new RooConstVar((apName + "_kappaLo").c_str(), "", normsys_vals[i].first);
                    auto *kHi = new RooConstVar((apName + "_kappaHi").c_str(), "", normsys_vals[i].second);
                    asymPows.add(*new AsymPow(apName.c_str(), apName.c_str(), *kLo, *kHi, *par));
                    continue;
                }

                if(approxSymmetricKappas(normsys_vals[i].first, normsys_vals[i].second)) {
                    pn->addLogNormal(normsys_vals[i].second, *par);
                } else {
                    pn->addAsymmLogNormal(normsys_vals[i].first, normsys_vals[i].second, *par);
                }
            }

            // Export flattens RooProduct siblings and ProcessNormalization::otherFactorList entries
            // into the same "normfactor" modifier, so they cannot be told apart here. Folding them
            // all into the ProcessNormalization is numerically identical to either arrangement.
            for(unsigned i = 0; i < normfactor_pars.size(); ++i){
                auto par = dynamic_cast<RooAbsReal*>(&normfactor_pars[i]);
                if (!par) RooJSONFactoryWSTool::error("Sum of FastVerticalInterpHistPdf2 importer: sample '" +
                                                      sampleName + "': normfactor is not a RooAbsReal");
                pn->addOtherFactor(*par);
            }

            if (asymPows.empty()) {
                coeff_list.add(*pn);
            } else {
                const std::string prodName = distName + "_norm_final_" + sampleName;
                RooArgList factors(*pn);
                factors.add(asymPows);
                coeff_list.add(*new RooProduct(prodName.c_str(), prodName.c_str(), factors));
            }

        } // end samples

        // The channel itself; wrapped below into RooProdPdf(distName) with its modifiers' constraints, if any.
        const std::string coreName = CombineHS3::channelCoreName(elem);
        RooAddPdf * sum = new RooAddPdf(coreName.c_str(), distName.c_str(), summand_list, coeff_list);
        tool->workspace()->import(*sum, RooFit::RecycleConflictNodes());
        sum = dynamic_cast<RooAddPdf*>(tool->workspace()->pdf(coreName.c_str()));
        if (!sum) throw std::runtime_error("Sum of FastVerticalInterpHistPdf2 importer: failed to import Sum of FastVerticalInterpHistPdf2 '" + coreName + "'");
        CombineHS3::wrapChannelInConstraints(tool, elem);
        return true;
        
    } //end import
};

#include "static_execute.h"

STATIC_EXECUTE( []() {
    using namespace RooFit::JSONIO;

    registerExporter<FastVerticalInterpHistPdf2Streamer>("FastVerticalInterpHistPdf2",false);
    registerExporter<SumOfFastVerticalInterpHistPdf2Streamer_RooAddition>("RooAddPdf", true);
    registerImporter<SumOfFastVerticalInterpHistPdf2Factory_RooAddition>("histfactory_dist",true);
});

}