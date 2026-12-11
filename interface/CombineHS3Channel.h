#ifndef HiggsAnalysis_CombinedLimit_CombineHS3Channel_h
#define HiggsAnalysis_CombinedLimit_CombineHS3Channel_h

// HS3: how the constraint terms of a channel are written and read.
//
// In the JSON
//   A modifier of a histfactory_dist can name the distribution that constrains its parameter:
//   `constraint` on normsys, histosys and normfactor, a list `constraints` (one per parameter) on
//   a shapefactor. The histfactory_dist then contains that constraint term. This is how ROOT 6.40
//   reads it. The exporters always write the name: ROOT 6.40 gives a normsys or histosys
//   without one a unit Gaussian of its own.
//
// Import
//   The importers build the channel as "<name>_model" and wrap it into
//   RooProdPdf(<name>, [<name>_model, constraints in the order the modifiers name them]).
//   ROOT's own HistFactory importer does the same.
//
// Export
//   - A product of one channel and constraints is written as one histfactory_dist with the name
//     of the product (exportConstrainedChannel). This covers the channel product of
//     text2workspace, RooProdPdf(pdf_bin<b>, [pdf_bin<b>_nuis, constraints, ...]), and the product
//     the importers build. The likelihood then refers to the channel directly. ROOT needs this:
//     it does not find the global observables of a constraint inside a factor of a product.
//   - text2workspace puts every constraint into every channel. A constraint on parameters that
//     the channel does not depend on is left out of the channel. If no channel of the model
//     depends on them, the constraint is listed in the "aux_distributions" of the likelihood.
//   - Any other product that contains channels (a counting model with several bins) is written
//     without the constraints that its channels name (exportProductWithoutNamedConstraints).

#include <string>
#include <vector>

class RooAbsArg;
class RooAbsPdf;
class RooProdPdf;
class RooJSONFactoryWSTool;
namespace RooFit {
namespace Detail {
class JSONNode;
}
} // namespace RooFit

namespace CombineHS3 {

/// The `constraint` names of all modifiers of a histfactory_dist node, in order of first reference.
std::vector<std::string> modifierConstraintNames(RooFit::Detail::JSONNode const &elem);

/// Name under which a histfactory_dist importer builds the channel itself: the distribution name,
/// or "<name>_model" if wrapChannelInConstraints() is going to wrap it.
std::string channelCoreName(RooFit::Detail::JSONNode const &elem);

/// To be called after the channel was imported under channelCoreName(elem): builds the RooProdPdf
/// <name> of the channel and the constraints its modifiers name. Does nothing if they name none.
void wrapChannelInConstraints(RooJSONFactoryWSTool *tool, RooFit::Detail::JSONNode const &elem);

/// The constraint of `par` among the factors of the product that exportConstrainedChannel() is
/// exporting at the moment: a factor named "<par>_Pdf..." that depends on par. For a parameter
/// "<x>_y" the factor is "<x>_Pdf...". Returns nullptr if there is none, or outside of that export.
/// It is needed because a model with its own copies of the pdfs (the b-only model) has its own
/// constraints, which a lookup by name in the workspace does not find.
RooAbsPdf const *channelConstraintOf(RooAbsArg const &par);

/// Export a RooProdPdf with channels among its factors (also inside nested products) as a
/// product_dist without the constraints that the channels' modifiers name. False if they name none.
bool exportProductWithoutNamedConstraints(RooJSONFactoryWSTool *tool, RooProdPdf const &prod,
                                          RooFit::Detail::JSONNode &elem);

/// Export a RooProdPdf of one channel (a direct factor) and constraints (also in nested products)
/// as the histfactory_dist of the channel, under the name of the product. Returns false, and
/// writes nothing, if a constraint is neither named by a modifier of the channel nor one on
/// parameters the channel does not depend on.
bool exportConstrainedChannel(RooJSONFactoryWSTool *tool, RooProdPdf const &prod, RooFit::Detail::JSONNode &elem);

} // namespace CombineHS3

#endif
