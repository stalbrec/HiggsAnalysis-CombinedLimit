#ifndef HiggsAnalysis_CombinedLimit_CombineHS3Input_h
#define HiggsAnalysis_CombinedLimit_CombineHS3Input_h

// Loading of HS3 JSON input files: `combine <file>.json` instead of a .root workspace.

#include <string>

class RooSimultaneous;
class RooSimultaneousOpt;
class RooWorkspace;
namespace RooStats {
class ModelConfig;
}

namespace CombineHS3 {

/// Reads the HS3 JSON file `fileName` into a new workspace "w" (RooJSONFactoryWSTool::importJSON),
/// and then corrects its ModelConfigs in two points:
///  - Constant nuisance parameters that no channel depends on are moved to the global observables.
///    ROOT does not find the global observables of a constraint inside a channel, if that channel
///    is a factor of a product (CombineHS3Channel.h).
///  - The constraints in the "aux_distributions" of a likelihood (the external constraints of the
///    ModelConfig) become factors of a channel product. Their parameters are added to the nuisance
///    parameters and global observables of the ModelConfig.
RooWorkspace *importWorkspace(std::string const &fileName);

/// Builds the RooSimultaneousOpt for `pdf`, the model pdf of `mc` that was imported from `fileName`.
/// For JSON input this replaces `new RooSimultaneousOpt(pdf, ...)`. The categories are added to the
/// observables of mc.
///
/// Where the constraints go: after the import, a channel contains the constraints that its
/// modifiers name (CombineHS3Channel.h). In a model from text2workspace the channels of the
/// RooSimultaneousOpt contain no constraints; all of them are extra constraints of the
/// RooSimultaneousOpt. This function brings the imported model into that form. The constraints are
/// taken out of the channels and added as extra constraints, in the order of text2workspace: the
/// datacard constraints in the order of the ModelConfig nuisance parameters, then the autoMCStats
/// constraints channel by channel.
///
/// The order matters for the fit: CachingSimNLL passes the parameters to the minimizer in the order
/// in which it finds the constraints, and the path Minuit takes depends on that order.
///
/// Channel masks are read from misc.CMS.channel_masks of the file.
RooSimultaneousOpt *makeSimultaneousOpt(RooWorkspace &w, RooStats::ModelConfig &mc, RooSimultaneous &pdf,
                                        std::string const &fileName, int verbose);

} // namespace CombineHS3

#endif
