// HS3 JSON export and import for FastVerticalInterpHistPdf2 (RooFit::JSONIO).
#include "../interface/CombineHS3Config.h"
#ifdef COMBINE_HAS_HS3
#include "../interface/VerticalInterpHistPdf.h"

#include <memory>

#include "RooFit.h"

#include "RooRealVar.h"

#include <set>

#include "RooFitHS3/RooJSONFactoryWSTool.h"
#include "RooFitHS3/JSONIO.h"
#include "CombineHS3Helpers.h"
#include "RooAddPdf.h"
#include "RooConstVar.h"
#include "RooRealVar.h"
#include "RooProduct.h"
#include "../interface/ProcessNormalization.h"
#include "../interface/AsymPow.h"
#include "../interface/CombineHS3Channel.h"
#include <map>
#include <string>
#include <vector>

using RooFit::Detail::JSONNode;


namespace {

using CombineHS3::approxSymmetricKappas;
using CombineHS3::getOrMakeParameter;
using CombineHS3::isSingleBinCountingDist;
using CombineHS3::readDoubleArray;
using CombineHS3::requirePlainModifierParameter;
using CombineHS3::writeConstNormFactor;
using CombineHS3::writeNormSys;

struct HistFactoryExportCtx;
std::string resolveConstraintPdfName(RooJSONFactoryWSTool *tool, HistFactoryExportCtx &ctx, RooAbsArg const &theta,
                                     bool searchAll = true);

void exportOtherFactorModifiers(RooJSONFactoryWSTool* tool, HistFactoryExportCtx &ctx, JSONNode& mods, RooAbsReal const* factor) {
  if (auto* rcv = dynamic_cast<RooConstVar const*>(factor)) {
    writeConstNormFactor(tool, mods, rcv->GetName(), rcv->getVal());
  } else if (auto* rrv = dynamic_cast<RooRealVar const*>(factor)) {
    auto& m = mods.append_child().set_map();
    m["name"] << rrv->GetName();
    m["parameter"] << rrv->GetName();
    m["type"] << "normfactor";
    // a rateParam with a constraint (a `param` line for it)
    if (const std::string constraint = resolveConstraintPdfName(tool, ctx, *rrv, false); !constraint.empty())
      m["constraint"] << constraint;
    tool->queueExport(*rrv);
  } else if (auto* prod = dynamic_cast<RooProduct const*>(factor)) {
    for (auto* comp : prod->realComponents()) {
      exportOtherFactorModifiers(tool, ctx, mods, static_cast<RooAbsReal*>(comp));
    }
  } else {
    // Any other function (e.g. a RooAddition) is written as a custom modifier that names it.
    auto& m = mods.append_child().set_map();
    m["name"] << factor->GetName();
    m["type"] << "custom";
    tool->queueExport(*factor);
  }
}


// The sample name: the process name stored on the pdf, else the name of the pdf.
static std::string fastVerticalInterpProcessName(const FastVerticalInterpHistPdf2 * pdf, unsigned ip)
{
  
  if (pdf && pdf->stringAttributes().count("combine.process")) {
    return pdf->getStringAttribute("combine.process");
  }
  
  if(pdf){
    return pdf->GetName();
  }
  
  return "proc_"+std::to_string(ip);
}


static std::unique_ptr<TH1D> readTH1D(RooFit::Detail::JSONNode const &arr, RooRealVar const &x, std::string const &hname)
{
    std::vector<double> contents = readDoubleArray(arr);
    
    // Bin errors are not read: FastVerticalInterpHistPdf2 has none.
    // The histogram is kept out of gDirectory. The caller owns it, and ROOT would warn about a
    // replaced histogram if a name came twice.
    bool oldAddDirStatus = TH1::AddDirectoryStatus();
    TH1::AddDirectory(false);
    auto h = std::make_unique<TH1D>(hname.c_str(), hname.c_str(), x.numBins(), x.getMin(), x.getMax());
    TH1::AddDirectory(oldAddDirStatus);
    for(int ib=1; ib<=x.numBins();++ib){
        h->SetBinContent(ib, contents[ib -1]);
    }
    return h;
}


/// What the functions below need to know about the channel that is being exported.
struct HistFactoryExportCtx {
   RooArgSet observables;                                //!< channel observables, for constraint lookup
   RooAbsArg const *channel = nullptr;                   //!< the exported channel pdf
   std::map<std::string, std::string> constraintCache;   //!< theta name -> constraint pdf name ("" = none)
   std::map<std::string, std::string> sampleConstraints; //!< parameter -> constraint name, reset per sample
   std::string sampleName;
};


std::string resolveConstraintPdfName(RooJSONFactoryWSTool *tool, HistFactoryExportCtx &ctx, RooAbsArg const &theta,
                                     bool searchAll)
{
   return CombineHS3::resolveConstraintPdfName(tool, theta, ctx.observables, ctx.constraintCache, searchAll);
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
   writeNormSys(tool, mods, theta, kappaLo, kappaHi, constraint);
}

/// The parts of the coefficient of one sample that this exporter can write.
struct CoefficientParts {
   ProcessNormalization const *pn = nullptr;     //!< at most one; may be absent
   std::vector<AsymPow const *> asymPows;        //!< yield effects of shape uncertainties (systeff_* in ShapeTools.py)
   std::vector<RooAbsReal const *> plainFactors; //!< factors that are a RooRealVar or RooConstVar
   RooAbsArg const *customCoeff = nullptr;       //!< a coefficient of any other class, written as a whole
};

/// Sort the coefficient of one sample into CoefficientParts. False, with the reason in `err`, if it
/// is a product with a factor of a class that cannot be written.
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

// Number of bins to export: the smallest number of active bins among the samples.
//
// Background: if the observable of a channel has fewer bins than the templates, text2workspace
// (ShapeTools.py) calls setActiveBins() on the samples that have shape uncertainties. Such a
// sample then uses only its active bins and is normalized over these bins alone.
// A sample without shape uncertainties keeps all its bins. For it, the exporter writes the first
// bins with the values the pdf evaluates to (croppedHead).
//
// Not supported: a sample with shape uncertainties that has more active bins than the others. Its
// normalization would depend on the parameters through bins outside the axis, which a
// histfactory_dist cannot describe. The export stops with an error.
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

// For a sample without shape uncertainties: its first nBins bins with the values the pdf evaluates
// to. That is: bins below 1e-9 are raised to 1e-9, then all active bins are normalized together.
// `headSum` gets the sum of the returned bins. It is below 1 if the sample has active bins beyond
// nBins. The imported sample is normalized over nBins only, so the exporter multiplies the yield
// of the sample by headSum.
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

// Sum of the first n bins. The exporter and the importer both use this function, so both get
// exactly the same sum (same order of additions).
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
        RooJSONFactoryWSTool::warning("SumOfFastVerticalInterpHistPdf2 '" + std::string(sum->GetName()) +
                                      "': no Processes found!");
        return false;
    } 

    std::set<RooRealVar const *> observables;
    for(auto summand : summands){
        auto const *hpdf = dynamic_cast<FastVerticalInterpHistPdf2 const *>(summand);
        // This exports RooAddPdfs of FastVerticalInterpHistPdf2, so if anything else is present, exit here.
        if(!hpdf) {
            RooJSONFactoryWSTool::warning("SumOfFastVerticalInterpHistPdf2 '" + std::string(sum->GetName()) +
                                          "': summand was something other than FastVerticalInterpHistPdf2!");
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

    // All coefficients are checked before anything is written into elem. An export that is
    // declined here leaves no half-written node behind and has queued nothing for export.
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
    const std::string distName = elem["name"].val();

    auto &axes = elem["axes"].set_seq();
    auto &ax = axes.append_child().set_map();

    std::string axname(x->GetName());
    RooJSONFactoryWSTool::testValidName(axname,false);
    ax["name"] << axname;
    // The axis range is written at the end as [0, nBins]; it is not taken from x. The observable
    // CMS_TH1obs_<channel> is only a bin index, and its range is not always [0, nBins]: a range of
    // [0, 1] with more than one bin occurs. With such a range the integral of every sample would
    // come out wrong by a factor of nBins on import.

    auto &samples = elem["samples"].set_seq();

    const int nBins = activeBins(summands, sum->GetName());

    for (unsigned ip = 0; ip < nProcs; ++ip) {
        auto * fvih = dynamic_cast<const FastVerticalInterpHistPdf2 *>(summands.at(ip));
        const std::string sampleName(fastVerticalInterpProcessName(fvih, ip));
        auto &s = samples.append_child().set_map();
        s["name"] << sampleName;

        const auto nominal = fvih->cacheNominal();

        // A pdf that was built from histograms in this session still has its input templates. They
        // are written as they came in, but only if nominal, up and down all have the same sum. The
        // constructor normalizes each template on its own, so inputs with different sums are not
        // what the pdf evaluates; in that case the normalized templates are written.
        auto const &inputMorphs = fvih->inputMorphs();
        bool useInput = fvih->inputNominal().fullsize() == unsigned(nBins) &&
                        inputMorphs.size() == fvih->coefList().size();
        if (useInput) {
            const double inputSum = sampleSum(fvih->inputNominal().Values().data(), nBins);
            for (auto const &hilo : inputMorphs) {
                for (auto const *t : {&hilo.first, &hilo.second}) {
                    useInput = useInput && t->fullsize() == unsigned(nBins) &&
                               std::abs(sampleSum(t->Values().data(), nBins) / inputSum - 1.) <= 1e-6;
                }
            }
        }

        auto &dataNode = s["data"].set_map();
        double yieldScale = 1.;
        double shapeSum = 1.;
        if (int(nominal.size()) > nBins) {
            // no shape uncertainties, and active bins beyond the axis (see activeBins())
            auto const head = croppedHead(nominal, nBins, yieldScale);
            RooJSONFactoryWSTool::exportArray(nBins, head.data(), dataNode["contents"]);
        } else {
            // the input nominal if it can be used (see above), else the normalized one
            auto const &input = fvih->inputNominal();
            auto const &contents = useInput ? input.Values() : nominal.Values();
            RooJSONFactoryWSTool::exportArray(nBins, contents.data(), dataNode["contents"]);
            shapeSum = sampleSum(contents.data(), nBins);
        }

        auto &mods = s["modifiers"].set_seq();

        // A nominal that does not sum to 1. This happens when setActiveBins() has raised negative
        // bins to 1e-9: it does not normalize again, so the nominal sums to some S > 1, and the up
        // and down templates written below sum to S as well. The templates are written as they
        // are, with a constant normfactor 1/S. The importer sees that modifier and builds the pdf
        // from templates that sum to S (keepInputScale()), which gives the original pdf back.
        if (std::abs(shapeSum - 1.) > 1e-6) {
            writeConstNormFactor(tool, mods, distName + "_" + sampleName + "_shape_norm", 1. / shapeSum);
        }

        ctx.sampleName = sampleName;
        ctx.sampleConstraints.clear();

        // One histosys for each shape uncertainty of the sample.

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
                RooJSONFactoryWSTool::error("smoothAlgo < 0 is not implemented yet.");
            }
            // The input templates if they can be used (see useInput above), else nominal +/- morph.
            const bool haveInput = useInput;
            for (int ib = 0; haveInput && ib<nBins; ++ib){
                hi[ib] = inputMorphs[icoeff].first[ib];
                lo[ib] = inputMorphs[icoeff].second[ib];
            }
            for (int ib = 0; !haveInput && ib<nBins; ++ib){
                hi[ib] = (morph_sum[ib]+morph_diff[ib])/2. + nominal[ib];
                lo[ib] = (morph_sum[ib]-morph_diff[ib])/2. + nominal[ib];
            }
            RooJSONFactoryWSTool::exportArray(nBins, hi.Values().data(), data["hi"].set_map()["contents"]);
            RooJSONFactoryWSTool::exportArray(nBins, lo.Values().data(), data["lo"].set_map()["contents"]);
            tool->queueExport(*coeff);
        }
        // The yield of the sample. decomposeCoefficient() has checked the coefficient above.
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
                writeConstNormFactor(tool, mods, distName + "_" + sampleName + "_norm_nominal", nom);
            }
            for (auto const *of : pn->otherFactorList()) {
                exportOtherFactorModifiers(tool, ctx, mods, static_cast<RooAbsReal const *>(of));
            }
        } else if (yieldScale != 1.) {
            writeConstNormFactor(tool, mods, distName + "_" + sampleName + "_norm_nominal", yieldScale);
        }


        for (auto const *ap : parts.asymPows) {
            exportNormSys(tool, ctx, mods, ap->theta(), ap->kappaLow().getVal(), ap->kappaHigh().getVal());
        }

        for (auto const *pf : parts.plainFactors) {
            exportOtherFactorModifiers(tool, ctx, mods, pf);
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

class SumOfFastVerticalInterpHistPdf2Streamer_RooAddition : public RooFit::JSONIO::Exporter {
public:
    bool autoExportDependants() const override {return false;}
    std::string const & key() const override { 
        static const std::string keystring("histfactory_dist");
        return keystring;
    }

    bool exportObject(RooJSONFactoryWSTool *tool, const RooAbsArg *p, JSONNode &elem) const override {
        auto sum = static_cast<const RooAddPdf *>(p);
        // TODO: split the RooAddPdf into sub-sums with the same binning and export those.
        if(sum) {
            bool retval = tryExportHistFactory(tool, sum, elem);
            if(!retval) return false;
            elem["type"] << key();

            return true;
        }
        return false;
    }

};

// The "<dist>_<sample>_shape_norm" modifier of a sample, or nullptr if it has none. This is the
// constant 1/S that the exporter writes for a nominal that sums to S != 1 (tryExportHistFactory).
RooFit::Detail::JSONNode const *shapeNormModifier(RooFit::Detail::JSONNode const &sample, std::string const &distName)
{
    auto const *mods = sample.find("modifiers");
    if (!mods) return nullptr;
    const std::string name = distName + "_" + sample["name"].val() + "_shape_norm";
    for (auto const &m : mods->children()) {
        if (m["type"].val() == "normfactor" && m["name"].val() == name) return &m;
    }
    return nullptr;
}

// True if all templates of every sample sum to 1: the nominal, and up and down of each histosys.
// For a sample with the "<dist>_<sample>_shape_norm" modifier they have to sum to the sum of the
// nominal instead. The tolerance of 1e-6 only has to tell normalized shapes from templates in
// events. The sums written by the exporter above are off by 1e-9 per empty bin at most.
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
        if (shapeNormModifier(s, elem["name"].val())) norm = sumOf(*contents);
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

        // A counting channel (one bin, only yield modifiers) is read by the counting importer.
        if (isSingleBinCountingDist(elem)) return false;

        // FastVerticalInterpHistPdf2 is a normalized shape with a separate yield. This importer
        // therefore takes only nodes whose templates are normalized, as the exporter above writes
        // them. Nodes with templates in events are left to other importers.
        if (!allTemplatesNormalized(elem)) return false;

        // Only one axis is supported.
        if (!elem.has_child("axes") || elem["axes"].num_children() != 1)
            throw std::runtime_error("Sum of FastVerticalInterpHistPdf2 importer: '" + distName +
                                     "' must have exactly one axis");

        RooArgSet observables = RooJSONFactoryWSTool::readAxes(elem);
        RooRealVar* x = dynamic_cast<RooRealVar*>(observables.first());

        // Ensure ONE exists (fixed at 1) in case ProcessNormalization has not a norm of its own.
        if (!tool->workspace()->arg("ONE")) {
            RooConstVar one("ONE", "ONE", 1.0);
            tool->workspace()->import(one, RooFit::RecycleConflictNodes());
        }

        // Samples
        if (!elem.has_child("samples") || elem["samples"].num_children() == 0)
            throw std::runtime_error("Sum of FastVerticalInterpHistPdf2  importer: '" + distName + "' has no samples");


        // What is built: a RooAddPdf with, for each sample, one FastVerticalInterpHistPdf2 (templates
        // and histosys parameters) and one coefficient (ProcessNormalization with the normsys and
        // the factors). `owned` holds the objects built here; the workspace import at the end
        // makes its own copies.
        std::vector<std::unique_ptr<RooAbsArg>> owned;
        auto keep = [&owned](auto *arg) { owned.emplace_back(arg); return arg; };
        RooArgList summand_list;
        RooArgList coeff_list;
        for(const auto &s : elem["samples"].children()){
            RooArgList histosys_coeff;
            TList histosys_funcs; // FastVerticalInterpHistPdf2 copies the contents
            histosys_funcs.SetOwner(true);
            const std::string sampleName = s["name"].val();
            if (!s.has_child("data") || !s["data"].has_child("contents")) {
                throw std::runtime_error("Sum of FastVerticalInterpHistPdf2 importer: sample '" + sampleName +
                                         "' missing data.contents");
            }

            const std::string nom_hname = distName + "_" + sampleName + "_nominal";
            auto h = readTH1D(s["data"]["contents"], *x, nom_hname);
            // the nominal template comes first
            histosys_funcs.Add(h.release());

            RooArgList normsys_pars;
            RooArgList normfactor_pars;
            std::vector<std::pair<double, double>> normsys_vals;
            // Parameters with a histosys on this sample. A normsys on one of them is the yield
            // effect of that shape uncertainty and becomes an AsymPow below.
            std::set<std::string> histosys_par_names;
            const bool keepScale = shapeNormModifier(s, distName) != nullptr;
            const std::string shapeNormName = distName + "_" + sampleName + "_shape_norm";

            // Which normsys becomes an AsymPow? The exporter writes the yield modifiers of a
            // sample in this order:
            //   1. the normsys of the ProcessNormalization,
            //   2. the factors (normfactor and custom modifiers),
            //   3. the normsys of the AsymPows (yield effects of shape uncertainties).
            // So a normsys after a factor is an AsymPow. A normsys before all factors belongs to
            // the ProcessNormalization, even if its parameter also has a histosys.
            // If the sample has no factor, the order says nothing. Then a normsys is taken as an
            // AsymPow if its parameter has a histosys.
            bool sampleHasFactor = false;
            if (s.has_child("modifiers")) {
                for (const auto &m : s["modifiers"].children()) {
                    const std::string mtype = m["type"].val();
                    if ((mtype == "normfactor" && m["name"].val() != shapeNormName) || mtype == "custom")
                        sampleHasFactor = true;
                }
            }
            bool factorSeen = false;
            std::vector<bool> normsys_after_factor;

            if (s.has_child("modifiers")) {
                for (const auto& m: s["modifiers"].children()) {
                    const std::string mtype = m["type"].val();
                    const std::string mname = m["name"].val();
                    if (mtype == "custom" ||
                        (mtype == "normfactor" && !(keepScale && mname == shapeNormName)))
                        factorSeen = true;

                    if (keepScale && mtype == "normfactor" && mname == shapeNormName) {
                        // The constant 1/S is not a yield factor: the pdf normalizes its templates
                        // itself (keepInputScale() below).
                    } else if (mtype == "normfactor"){
                        // this includes the constant "<dist>_<sample>_norm_nominal"
                        RooRealVar &p = getOrMakeParameter(tool, mname, 1.0, 0.0, 10.0);
                        normfactor_pars.add(p);
                    }else if (mtype == "custom") {
                        // A function that scales the yield. It has to be in the workspace already.
                        RooAbsReal* obj = tool->workspace()->function(mname);
                        if (!obj) {
                            throw std::runtime_error("Sum of FastVerticalInterpHistPdf2 importer: custom modifier '" +
                                                     mname + "' on sample '" + sampleName +
                                                     "' not yet imported, there seems to be a priority/ordering issue");
                        }
                        normfactor_pars.add(*obj);

                    } else if (mtype == "staterror") {
                        return false;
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
                        // The constructor expects up before down.
                        histosys_funcs.Add(high.release());
                        histosys_funcs.Add(low.release());
                        histosys_coeff.add(p);
                        histosys_par_names.insert(parname);

                    } else {
                    throw std::runtime_error("Sum of FastVerticalInterpHistPdf2 importer: modifier type '" + mtype +
                                             "' on sample '" + sampleName + "' is not supported by this Sum of "
                                             "FastVerticalInterpHistPdf2 importer yet");
                    }

                } // end modifiers loop
            }
            std::string summand_name = distName + "_" +sampleName; 
            auto *fvih = keep(new FastVerticalInterpHistPdf2(
                summand_name.c_str(), summand_name.c_str(), *x, histosys_funcs, histosys_coeff));
            if (keepScale) fvih->keepInputScale();
            fvih->setStringAttribute("combine.process", sampleName.c_str());
            summand_list.add(*fvih);

            // The nominal value is 1 here. The yield of the sample is the constant
            // "<dist>_<sample>_norm_nominal", which is one of the factors added below.
            const std::string pnName = distName + "_processnorm_" +sampleName;
            auto *pn = keep(new ProcessNormalization(pnName.c_str(), pnName.c_str(), 1.));

            // The yield effect of a shape uncertainty: text2workspace builds a separate AsymPow for
            // it and multiplies it with the ProcessNormalization. The same is done here, so that the
            // imported model has the same objects. The value would be the same if it were an
            // asymmetric log-normal inside the ProcessNormalization.
            RooArgList asymPows;
            std::set<std::string> promoted;
            for(unsigned i = 0; i < normsys_pars.size(); ++i){
                auto par = dynamic_cast<RooAbsReal*>(&normsys_pars[i]);
                if (!par) RooJSONFactoryWSTool::error("Sum of FastVerticalInterpHistPdf2 importer: sample '" +
                                                      sampleName + "': normsys parameter is not a RooAbsReal");
                const std::string parname(par->GetName());

                // At most one AsymPow per parameter. A parameter with both a `shape` and an `lnN`
                // line has two normsys; the other one goes into the ProcessNormalization.
                const bool asymPowPosition = !sampleHasFactor || normsys_after_factor[i];
                if (asymPowPosition && histosys_par_names.count(parname) && promoted.insert(parname).second) {
                    const std::string apName = distName + "_asympow_" + sampleName + "_" + parname;
                    auto *kLo = keep(new RooConstVar((apName + "_kappaLo").c_str(), "", normsys_vals[i].first));
                    auto *kHi = keep(new RooConstVar((apName + "_kappaHi").c_str(), "", normsys_vals[i].second));
                    asymPows.add(*keep(new AsymPow(apName.c_str(), apName.c_str(), *kLo, *kHi, *par)));
                    continue;
                }

                if(approxSymmetricKappas(normsys_vals[i].first, normsys_vals[i].second)) {
                    pn->addLogNormal(normsys_vals[i].second, *par);
                } else {
                    pn->addAsymmLogNormal(normsys_vals[i].first, normsys_vals[i].second, *par);
                }
            }

            // In the JSON, a factor inside the ProcessNormalization and a factor next to it in a
            // RooProduct look the same. All of them go into the ProcessNormalization; the value is
            // the same.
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
                coeff_list.add(*keep(new RooProduct(prodName.c_str(), prodName.c_str(), factors)));
            }

        } // end samples

        // The channel pdf. If its modifiers name constraints, it is wrapped into a RooProdPdf with them.
        const std::string coreName = CombineHS3::channelCoreName(elem);
        RooAddPdf sum(coreName.c_str(), distName.c_str(), summand_list, coeff_list);
        tool->workspace()->import(sum, RooFit::RecycleConflictNodes());
        if (!dynamic_cast<RooAddPdf*>(tool->workspace()->pdf(coreName.c_str())))
            throw std::runtime_error("Sum of FastVerticalInterpHistPdf2 importer: failed to import Sum of "
                                     "FastVerticalInterpHistPdf2 '" + coreName + "'");
        CombineHS3::wrapChannelInConstraints(tool, elem);
        return true;
        
    } //end import
};

#include "static_execute.h"

STATIC_EXECUTE( []() {
    using namespace RooFit::JSONIO;

    registerExporter<SumOfFastVerticalInterpHistPdf2Streamer_RooAddition>("RooAddPdf", true);
    registerImporter<SumOfFastVerticalInterpHistPdf2Factory_RooAddition>("histfactory_dist",true);
});

}
#endif // COMBINE_HAS_HS3
