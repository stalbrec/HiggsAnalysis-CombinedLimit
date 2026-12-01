#ifndef ROO_SIM_OPT_PDF
#define ROO_SIM_OPT_PDF

/** Trick RooSimultaneous */

#include "RooSimultaneous.h"
#include "RooListProxy.h"

#include <string>

class RooWorkspace;

class RooSimultaneousOpt : public RooSimultaneous {
public:
	RooSimultaneousOpt(){};
  RooSimultaneousOpt(const char* name, const char* title, RooAbsCategoryLValue& indexCat) :
        RooSimultaneous(name, title, indexCat),
        _extraConstraints("extraConstraints", "Extra constraint terms independent on the category",this),
        _channelMasks("channelMasks", "Terms or expressions that mask particular channels", this)  {}
  RooSimultaneousOpt(const RooSimultaneous &any, const char* name=0) :
        RooSimultaneous(any, name),
        _extraConstraints("extraConstraints", "Extra constraint terms independent on the category",this),
        _channelMasks("channelMasks", "Terms or expressions that mask particular channels", this)
        {
            const RooSimultaneousOpt * opt = dynamic_cast<const RooSimultaneousOpt *>(&any);
            if (opt) _extraConstraints.add(opt->extraConstraints(), true);
        }
  RooSimultaneousOpt(const RooSimultaneousOpt &other, const char* name=0) :
        RooSimultaneous(other, name),
        _extraConstraints("extraConstraints", this, other._extraConstraints),
        _channelMasks("channelMasks", this, other._channelMasks)  {}

  RooSimultaneousOpt *clone(const char* name=0) const override { return new RooSimultaneousOpt(*this, name); }

#if ROOT_VERSION_CODE < ROOT_VERSION(6,30,0)
  RooAbsReal* createNLL(RooAbsData& data, const RooLinkedList& cmdList) override;

  std::unique_ptr<RooAbsReal> createNLLPassthrough(RooAbsData& data, const RooLinkedList& cmdList) {
    return std::unique_ptr<RooAbsReal>{RooAbsPdf::createNLL(data, cmdList)};
  }
#else
  std::unique_ptr<RooAbsReal> createNLLImpl(RooAbsData& data, const RooLinkedList& cmdList) override;

  // To override the specific likelihood creation code path for the RooSimultaneousOpt.
  std::unique_ptr<RooAbsReal> createNLLPassthrough(RooAbsData& data, const RooLinkedList& cmdList) {
    return RooAbsPdf::createNLLImpl(data, cmdList);
  }
#endif

  const RooArgList & extraConstraints() const { return _extraConstraints; }
  const RooArgList & channelMasks() const { return _channelMasks; }

  void addExtraConstraint(const RooAbsPdf &pdf) ;
  void addExtraConstraints(const RooAbsCollection &pdfs) ;
  void addChannelMasks(const RooArgList &args);

  // HS3 and channel masks: the model is exported without the masks applied. The masks are written
  // as constant parameters, and which channel has which mask is written to
  // misc.CMS.channel_masks = {"<channel label>": "<mask name>"}.
  // exportJSON: RooJSONFactoryWSTool::exportJSON plus that entry. The entry is taken from every
  // RooSimultaneousOpt with masks in ws; false if they do not agree.
  // importChannelMasksJSON: reads the entry from an HS3 file and sets the masks from the objects
  // with these names in ws. True if there is no entry (no masks), false if the entry does not fit
  // the model.
  static bool exportJSON(RooWorkspace &ws, const std::string &fileName);
  bool importChannelMasksJSON(const std::string &fileName, RooWorkspace &ws);
private:
  ClassDefOverride(RooSimultaneousOpt,3) // Variant of RooSimultaneous that can put together binned and unbinned stuff 

  RooListProxy _extraConstraints;  //  List of extra constraint terms
  RooListProxy _channelMasks;

};

#endif
