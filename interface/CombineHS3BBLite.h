#ifndef HiggsAnalysis_CombinedLimit_CombineHS3BBLite_h
#define HiggsAnalysis_CombinedLimit_CombineHS3BBLite_h

// HS3 export of the autoMCStats (Barlow-Beeston-lite) bin parameters of CMSHistErrorPropagator and
// CMSHistSum.
//
// This file covers bins with one parameter for the sum of all processes (bin type 1). Bins of a
// CMSHistSum with one parameter per process (types 2, 3) are written by its histfactory exporter
// (CMSHistSumHS3.cc, exportPerProcessBinSamples).
//
// Combine, bin type 1:  n_j = S_j(theta) + x_j * E_j(theta),  x_j ~ Gauss(x_j_In | x_j, 1),
//                       E_j(theta) = sqrt(sum_p c_p(theta)^2 e_pj^2).
// HS3:                  n_j = S_j(theta) + y_j,  with the constraint
//                       gaussian_dist(x = x_j_In, mean = y_j / E_j(theta), sigma = 1).
// With y_j = x_j * E_j(theta) the two are the same likelihood.
//
// In the JSON, y_j is the parameter of an unconstrained `shapefactor` on a sample `mcstat` with
// contents 1. A shapefactor needs a parameter in every bin. A bin without a term (type 0, or beyond
// the active bins of the propagator) therefore has contents 0 in `mcstat` and uses the y_j of a
// neighbouring bin.
//
// One difference remains: Combine raises a bin total below 1e-9 to 1e-9, and a histfactory_dist
// has no such floor. The two likelihoods differ only where a bin total falls below it.
//
// Objects written for a bin parameter <x> (e.g. prop_binch1_bin3):
//   <x>_y             the parameter y_j, without a range
//   <x>_E, <x>_mean   the functions E_j and y_j / E_j
//   <prop>_norm_<p>   c_p of process p as a generic expression (not written if c_p is a plain
//                     parameter or a constant)
//   <x>_Pdf           the constraint, under its old name
//
// Two models that share x_j: the b-only model has its own propagator (prop_bin<ch>_bonly), with the
// same x_j but another E_j. It gets its own functions <x>_E_<tag> and <x>_mean_<tag>, and a copy
// <x>_Pdf_<tag> of the constraint (tag: "bonly"). During the export, its channel products use these
// copies. Products that contain such a constraint are copied as well (<product>_<tag>).
// y_j is shared: in that model it stands for x_j * E_j^<tag>.

#include <map>
#include <string>
#include <vector>

class RooAbsArg;
class RooAbsPdf;
class RooAbsReal;
class RooArgSet;
class RooRealVar;
class RooWorkspace;
namespace RooStats {
class ModelConfig;
}

namespace CombineHS3 {

/// Exists for the duration of an export. The constructor builds the objects above in `ws`, for every
/// CMSHistErrorPropagator and CMSHistSum with type-1 bin parameters, and replaces x_j by y_j in the
/// nuisance parameters of every ModelConfig. The destructor puts the x_j back; the new objects stay
/// in the workspace.
/// Throws std::runtime_error for a CMSHistErrorPropagator with bin types 2 or 3 (cannot be written).
class BBLiteExport {
public:
   explicit BBLiteExport(RooWorkspace &ws);
   ~BBLiteExport();
   BBLiteExport(BBLiteExport const &) = delete;
   BBLiteExport &operator=(BBLiteExport const &) = delete;

   /// The instance of the export in progress, or nullptr.
   static BBLiteExport const *active();

   /// y_j per bin (nullptr for bins without a type-1 term) of this CMSHistErrorPropagator / CMSHistSum, or nullptr if
   /// it has no reparameterized bins.
   std::vector<RooRealVar *> const *binParameters(RooAbsArg const &prop) const;
   /// The constraint of x_j per bin (as binParameters(); for a model with its own copies, the copy), or nullptr.
   std::vector<RooAbsPdf *> const *binConstraints(RooAbsArg const &prop) const;
   /// For a constraint Gauss(x_In | x_j, 1) of a bin parameter: its mean function y_j / E_j, or nullptr.
   RooAbsReal *meanFor(RooAbsArg const &constraint) const;

private:
   std::map<std::string, std::vector<RooRealVar *>> ys_; // propagator name -> y_j per bin
   std::map<std::string, std::vector<RooAbsPdf *>> cons_; // propagator name -> constraint of x_j per bin
   std::map<std::string, RooAbsReal *> means_;           // constraint name -> mean function
   struct Redirect {
      RooAbsArg *product, *original, *replacement;
   };
   std::vector<Redirect> redirects_; // channel factors replaced for the export
   std::vector<std::pair<RooStats::ModelConfig *, RooArgSet *>> savedNuisances_;
   std::vector<std::pair<RooRealVar *, double>> savedErrors_; // x_j errors, removed during the export
   BBLiteExport const *previous_;
};

} // namespace CombineHS3

#endif
