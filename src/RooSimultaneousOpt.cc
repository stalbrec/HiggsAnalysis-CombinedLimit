#include "../interface/RooSimultaneousOpt.h"
#include "../interface/CachingNLL.h"
#include "../interface/Combine.h"
#include "../interface/CombineHS3Config.h"

#include <RooCmdConfig.h>
#include <RooWorkspace.h>
#ifdef COMBINE_HAS_HS3
#include "../interface/CombineHS3BBLite.h"
#include <RooFit/Detail/JSONInterface.h>
#include <RooFitHS3/RooJSONFactoryWSTool.h>
#include <RooProdPdf.h>
#include <RooStats/ModelConfig.h>
#endif

#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <vector>

#if ROOT_VERSION_CODE < ROOT_VERSION(6,30,0)
RooAbsReal* 
RooSimultaneousOpt::createNLL(RooAbsData& data, const RooLinkedList& cmdList) 
#else
std::unique_ptr<RooAbsReal>
RooSimultaneousOpt::createNLLImpl(RooAbsData& data, const RooLinkedList& cmdList) 
#endif
{
#if ROOT_VERSION_CODE >= ROOT_VERSION(6, 36, 0)
  // Match the printout of https://github.com/root-project/root/blob/a6ec2bd88e82f46f131cece8b3cc6b357c756f02/roofit/roofitcore/src/FitHelpers.cxx#L594
  auto timingScope = std::make_unique<ROOT::Math::Util::TimingScope>(
      [this](std::string const& msg) { oocoutI(this, Fitting) << msg << std::endl; }, "Creation of NLL object took");
#endif
  auto nll = std::make_unique<cacheutils::CachingSimNLL>(this, &data);
  nll->setChannelMasks(this->channelMasks());
#if ROOT_VERSION_CODE < ROOT_VERSION(6,30,0)
    return nll.release();
#else
    return nll;
#endif
}

void
RooSimultaneousOpt::addExtraConstraint(const RooAbsPdf &pdf)
{
    if (!_extraConstraints.contains(pdf)) _extraConstraints.add(pdf);
}

void
RooSimultaneousOpt::addExtraConstraints(const RooAbsCollection &pdfs)
{
    if (_extraConstraints.getSize() == 0) {
        // fast (hopefully)
        _extraConstraints.add(pdfs);
    } else {
        // slow
        for (RooAbsArg *a : pdfs) {
            if (!_extraConstraints.contains(*a)) _extraConstraints.add(*a);
        }
    }
}

void
RooSimultaneousOpt::addChannelMasks(const RooArgList &args)
{
    if (args.getSize() != indexCat().numTypes()) {
        std::cerr << "RooSimultaneousOpt: number of channel masks must equal number of channels\n";
        return;
    }
    _channelMasks.removeAll();
    _channelMasks.add(args);
}

#ifdef COMBINE_HAS_HS3
namespace {
// CachingSimNLL pairs mask i with category bin i (setBin(i)), whatever the state indices are.
std::map<std::string, std::string> channelMaskNames(const RooSimultaneousOpt &pdf)
{
    std::map<std::string, std::string> out;
    std::unique_ptr<RooAbsCategoryLValue> cat{static_cast<RooAbsCategoryLValue *>(pdf.indexCat().Clone())};
    for (int i = 0, n = pdf.channelMasks().getSize(); i < n; ++i) {
        cat->setBin(i);
        out[cat->getLabel()] = pdf.channelMasks().at(i)->GetName();
    }
    return out;
}
// text2workspace puts every constraint into every channel. A modifier can only name the
// constraint of a parameter that its channel depends on. So a constraint on parameters that no
// channel of a model depends on (e.g. a signal-only nuisance parameter in the b-only model) cannot
// be written that way. For the export it is taken out of the channel products and made an external
// constraint of the ModelConfig, which ROOT writes as "aux_distributions" of the likelihood.
// The destructor puts everything back.
// ponytail: a constraint in a product that two models share (the nuisancePdf of a counting card)
// stays where it is; such models keep their product_dist.
struct AuxConstraints {
    struct Moved {
        RooProdPdf *prod;
        RooArgList kept, tail; // the factors from the first removed one on: those left, and all
    };
    std::vector<Moved> moved;
    std::vector<std::pair<RooStats::ModelConfig *, RooArgSet>> previous; // empty set: there was none
    RooWorkspace &ws;

    explicit AuxConstraints(RooWorkspace &w) : ws(w)
    {
        std::vector<RooStats::ModelConfig *> mcs;
        for (TObject *obj : ws.allGenericObjects()) {
            auto *mc = dynamic_cast<RooStats::ModelConfig *>(obj);
            if (mc && mc->GetPdf() && mc->GetObservables()) mcs.push_back(mc);
        }
        std::map<RooAbsPdf *, RooArgSet> auxOf;
        for (auto *mc : mcs) {
            RooAbsPdf *pdf = mc->GetPdf();
            if (!auxOf.count(pdf)) {
                RooArgSet others;
                for (auto *o : mcs) {
                    if (o->GetPdf() == pdf) continue;
                    std::unique_ptr<RooArgSet> oc{o->GetPdf()->getComponents()};
                    others.add(*oc, /*silent=*/true);
                }
                auxOf.emplace(pdf, find(*pdf, *mc->GetObservables(), others)); // not operator=, which assigns values
            }
            RooArgSet const &aux = auxOf.at(pdf);
            if (aux.empty()) continue;
            RooArgSet ext(aux);
            if (auto const *old = mc->GetExternalConstraints()) {
                previous.emplace_back(mc, *old);
                ext.add(*old, /*silent=*/true);
            } else {
                previous.emplace_back(mc, RooArgSet());
            }
            mc->SetExternalConstraints(ext);
        }
    }

    RooArgSet find(RooAbsPdf &pdf, RooArgSet const &obs, RooArgSet const &others)
    {
        std::unique_ptr<RooArgSet> comps{pdf.getComponents()};
        RooArgSet channelPars;
        std::vector<RooAbsArg *> constraints;
        for (RooAbsArg *c : *comps) {
            if (!dynamic_cast<RooAbsPdf *>(c) || dynamic_cast<RooProdPdf *>(c) || dynamic_cast<RooSimultaneous *>(c)) continue;
            if (!c->dependsOn(obs)) { constraints.push_back(c); continue; }
            RooArgSet pars;
            c->getParameters(&obs, pars);
            channelPars.add(pars, /*silent=*/true);
        }
        RooArgSet aux;
        std::map<RooProdPdf *, RooArgSet> removals;
        for (RooAbsArg *c : constraints) {
            RooArgSet pars;
            c->getParameters(nullptr, pars);
            if (pars.overlaps(channelPars)) continue;
            std::vector<RooProdPdf *> prods;
            bool movable = true;
            for (RooAbsArg *client : c->clients()) {
                if (!comps->containsInstance(*client)) continue;
                auto *prod = dynamic_cast<RooProdPdf *>(client);
                // an extra constraint of a RooSimultaneousOpt is detached for the export anyway
                if (!prod) { movable = movable && dynamic_cast<RooSimultaneousOpt *>(client); continue; }
                if (others.containsInstance(*prod)) movable = false;
                prods.push_back(prod);
            }
            if (!movable) continue;
            aux.add(*c);
            for (auto *prod : prods) removals[prod].add(*c, /*silent=*/true);
        }
        for (auto &[prod, removed] : removals) {
            Moved m{prod, {}, {}};
            bool inTail = false;
            for (RooAbsArg *f : prod->pdfList()) {
                inTail = inTail || removed.containsInstance(*f);
                if (!inTail) continue;
                m.tail.add(*f);
                if (!removed.containsInstance(*f)) m.kept.add(*f);
            }
            prod->removePdfs(removed);
            moved.push_back(std::move(m));
        }
        return aux;
    }

    ~AuxConstraints()
    {
        for (auto &m : moved) {
            m.prod->removePdfs(m.kept);
            m.prod->addPdfs(m.tail);
        }
        for (auto &[mc, old] : previous) {
            if (old.empty()) ws.removeSet((std::string(mc->GetName()) + "_ExternalConstraints").c_str());
            else mc->SetExternalConstraints(old);
        }
    }
};
} // namespace

bool
RooSimultaneousOpt::exportJSON(RooWorkspace &ws, const std::string &fileName)
{
    std::map<std::string, std::string> masks;
    for (RooAbsArg *arg : ws.components()) {
        auto *opt = dynamic_cast<RooSimultaneousOpt *>(arg);
        if (!opt || opt->channelMasks().getSize() == 0) continue;
        for (auto const &[channel, mask] : channelMaskNames(*opt)) {
            auto [it, inserted] = masks.emplace(channel, mask);
            if (!inserted && it->second != mask) {
                std::cerr << "RooSimultaneousOpt::exportJSON: channel " << channel << " has masks " << it->second
                          << " and " << mask << "\n";
                return false;
            }
        }
    }
    // The extra constraints are detached for the export. They are written where the modifiers of the
    // channels name them (CombineHS3Channel.h). If they stayed attached, ROOT would export them first,
    // as servers of the RooSimultaneousOpt. The order of distributions, parameters and domains would
    // then differ from a second export of the imported JSON, where they are inside the channels (or
    // not attached at all, after a plain ROOT import). A constraint that no modifier names is still
    // written, as a server of another object or as a top-level pdf.
    AuxConstraints aux(ws); // before the extra constraints are detached: it looks for them
    struct Detached {
        RooSimultaneousOpt *opt;
        RooArgList constraints;
    };
    std::vector<Detached> detached;
    for (RooAbsArg *arg : ws.components()) {
        auto *opt = dynamic_cast<RooSimultaneousOpt *>(arg);
        if (!opt || opt->_extraConstraints.getSize() == 0) continue;
        detached.push_back({opt, RooArgList(opt->_extraConstraints)});
        opt->_extraConstraints.removeAll();
    }
    struct Restore {
        std::vector<Detached> &d;
        ~Restore() { for (auto &x : d) x.opt->_extraConstraints.add(x.constraints); }
    } restore{detached};

    // autoMCStats bin parameters as y_j (CombineHS3BBLite.h), for the duration of the export
    std::unique_ptr<CombineHS3::BBLiteExport> bblite;
    try {
        bblite = std::make_unique<CombineHS3::BBLiteExport>(ws);
    } catch (std::exception const &e) {
        std::cerr << "RooSimultaneousOpt::exportJSON: " << e.what() << "\n";
        return false;
    }

    RooJSONFactoryWSTool tool(ws);
    if (masks.empty()) return tool.exportJSON(fileName);

    std::unique_ptr<RooFit::Detail::JSONTree> tree = RooFit::Detail::JSONTree::create(tool.exportJSONtoString());
    auto &node = tree->rootnode().get("misc", "CMS", "channel_masks").set_map();
    for (auto const &[channel, mask] : masks) node[channel] << mask;
    std::ofstream out(fileName);
    if (!out) return false;
    tree->rootnode().writeJSON(out);
    return bool(out);
}

bool
RooSimultaneousOpt::importChannelMasksJSON(const std::string &fileName, RooWorkspace &ws)
{
    std::ifstream in(fileName);
    if (!in) return false;
    std::unique_ptr<RooFit::Detail::JSONTree> tree = RooFit::Detail::JSONTree::create(in);
    const RooFit::Detail::JSONNode *node = tree->rootnode().find("misc", "CMS", "channel_masks");
    if (!node) return true;
    if (!node->is_map()) return false;
    std::map<std::string, std::string> masks;
    for (auto const &child : node->children()) masks[child.key()] = child.val();

    RooArgList list;
    std::unique_ptr<RooAbsCategoryLValue> cat{static_cast<RooAbsCategoryLValue *>(indexCat().Clone())};
    for (int i = 0, n = cat->numBins(nullptr); i < n; ++i) {
        cat->setBin(i);
        auto it = masks.find(cat->getLabel());
        RooAbsReal *mask = it == masks.end() ? nullptr : dynamic_cast<RooAbsReal *>(ws.arg(it->second.c_str()));
        if (!mask) {
            std::cerr << "RooSimultaneousOpt::importChannelMasksJSON: no mask for channel " << cat->getLabel() << "\n";
            return false;
        }
        list.add(*mask);
        masks.erase(it);
    }
    if (!masks.empty()) {
        std::cerr << "RooSimultaneousOpt::importChannelMasksJSON: mask for unknown channel "
                  << masks.begin()->first << "\n";
        return false;
    }
    addChannelMasks(list);
    return true;
}

#else // no HS3 support with this ROOT version

bool
RooSimultaneousOpt::exportJSON(RooWorkspace &, const std::string &)
{
    std::cerr << "RooSimultaneousOpt::exportJSON: built without HS3 JSON support (needs ROOT >= 6.40)\n";
    return false;
}

bool
RooSimultaneousOpt::importChannelMasksJSON(const std::string &, RooWorkspace &)
{
    std::cerr << "RooSimultaneousOpt::importChannelMasksJSON: built without HS3 JSON support (needs ROOT >= 6.40)\n";
    return false;
}

#endif // COMBINE_HAS_HS3
