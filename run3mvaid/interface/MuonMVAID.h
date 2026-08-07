#ifndef MuonMVAID_h
#define MuonMVAID_h

#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/Framework/interface/stream/EDProducer.h"
#include "FWCore/Utilities/interface/StreamID.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/Framework/interface/ESHandle.h"

#include "DataFormats/MuonReco/interface/Muon.h"
#include "DataFormats/PatCandidates/interface/Muon.h"
#include "DataFormats/PatCandidates/interface/PackedCandidate.h"
#include "DataFormats/PatCandidates/interface/PackedGenParticle.h"
#include "DataFormats/PatCandidates/interface/CompositeCandidate.h"

#include <TLorentzVector.h>
#include <TVector.h>
#include <TMatrix.h>
#include <algorithm>

#include "XGBooster.h"
#include "CommonTools.h"

// 
// MiniRun3IdProducer is designed to add Run3 mva id to miniaod
//

using namespace std;
typedef reco::Candidate::LorentzVector LorentzVector;
typedef pair<const reco::MuonChamberMatch*, const reco::MuonSegmentMatch*> MatchPair;


class MuonMVAID {

public:

  MuonMVAID(const edm::ParameterSet &iConfig);
  ~MuonMVAID() {};

  // AOD: reco::Muon TrackRefs point into the track collections of the input
  // file, which are present there.
  vector<float> produce(const std::vector<reco::Muon>& muons);

  // MINIAOD: pat::Muon carries its inner / global / standalone tracks
  // embedded in the object itself. The TrackRefs of the underlying reco::Muon
  // still point at the AOD track collections, which are NOT in MINIAOD, so a
  // pat::Muon must never be sliced down to reco::Muon before being evaluated
  // -- dereferencing those refs throws ProductNotFound. This overload keeps
  // the pat::Muon intact so the embedded tracks are the ones used.
  vector<float> produce(const std::vector<pat::Muon>& muons);


private:
  // GenMatchInfo getGenMatchInfo( const pat::PackedCandidate& track1,
  // const pat::PackedCandidate& track2);
  // Shared evaluation. Every quantity is read back off mu_cand, so whichever
  // of the two produce() overloads built it decides where the tracks come
  // from. Returns the MVA score, or -99 if the muon cannot be evaluated.
  float evaluate(pat::Muon& mu_cand);
  void fillMatchInfo(pat::Muon& cand, const pat::Muon& muon);
  void fillSoftMva(pat::Muon& mu_cand);

  // ----------member data ---------------------------

  vector<string> features_;
  vector<string> xgboost_models_;
  vector<string> xgboost_variable_names_;
  vector<XGBooster> softMuonMva_;
};

#endif
