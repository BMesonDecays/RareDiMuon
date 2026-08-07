// -*- C++ -*-
//
// Package:    RareDiMuon/BMMAnalyzer
// Class:      BMMAnalyzer
//
/**\class BMMAnalyzer BMMAnalyzer.cc RareDiMuon/BMMAnalyzer/plugins/BMMAnalyzer.cc

 Description: ntupliser for B0(s) -> mu+ mu- on MINIAOD, together with the
              B+ -> J/psi K+ normalization channel, the Bs -> J/psi phi
              lifetime control channel, and the two-body hadronic decays
              that peak under the B0 mass window.

 Implementation:
     Vertex and lifetime machinery follows BsToJpsiPhiAnalysis; the trigger
     section is the MINIAOD counterpart of the AOD one in RadiativeAnalysis.
*/
//
// Original Author:  Alibordi Muhammad
//         Created:  Wed, 29 Jul 2026 19:43:56 GMT
//
//

#include "RareDiMuon/BMMAnalyzer/interface/BMMAnalyzer.h"

using namespace std;
using namespace edm;
using namespace reco;

namespace {
  const float  kNoVal   = -9999999.f;
  // speed of light, cm/ps -- converts a proper decay length into a proper time
  const double kCcmPerPs = 0.0299792458;

  inline float safeDiv(double num, double den) {
    return (fabs(den) > 1e-12) ? float(num / den) : kNoVal;
  }
}

// ===========================================================================
//  construction
// ===========================================================================
BMMAnalyzer::BMMAnalyzer(const edm::ParameterSet& iConfig)
    : bmmRootTree_(nullptr),
      muonMVAIDProducer_(nullptr),
      theConfig_(iConfig),
      nominalMuonMass(0.1056583755),
      nominalKaonMass(0.493677),
      nominalPionMass(0.13957039),
      nominalProtonMass(0.9382720813),
      nominalElectronMass(0.00051099895),
      nominalJpsiMass(3.0969),
      nominalPsi2SMass(3.6861),
      nominalPhiMass(1.019461) {

  isMCstudy_  = iConfig.getParameter<bool>("isMCstudy");
  isMINIAOD_  = iConfig.getParameter<bool>("isMINIAOD");
  outputFile_ = iConfig.getUntrackedParameter<std::string>("outputFile");
  verbose_    = iConfig.getParameter<bool>("verbose");

  generatorInfoTok  = consumes<GenRunInfoProduct, edm::InRun>(edm::InputTag("generator"));
  genFilterTok      = consumes<GenFilterInfo, edm::InLumi>(edm::InputTag("genFilterEfficiencyProducer"));
  genEventInfoTok   = consumes<GenEventInfoProduct>(edm::InputTag("generator"));
  genParticlesTok   = consumes<edm::View<reco::GenParticle> >(iConfig.getParameter<edm::InputTag>("genParticlesLabel"));

  MuonTagTok        = consumes<std::vector<pat::Muon> >(iConfig.getParameter<edm::InputTag>("MuonTag"));
  PFCandTagTok      = consumes<std::vector<pat::PackedCandidate> >(iConfig.getParameter<edm::InputTag>("pfCandTag"));
  lostTrackTok      = consumes<std::vector<pat::PackedCandidate> >(iConfig.getParameter<edm::InputTag>("lostTrackTag"));
  PUInfoTok         = consumes<edm::View<PileupSummaryInfo> >(iConfig.getParameter<edm::InputTag>("PUInfo"));
  vertexBeamSpotTok = consumes<reco::BeamSpot>(iConfig.getParameter<edm::InputTag>("vertexBeamSpot"));
  primaryvertexTok  = consumes<std::vector<reco::Vertex> >(iConfig.getParameter<edm::InputTag>("primaryvertex"));
  triggerbitsTok    = consumes<edm::TriggerResults>(iConfig.getParameter<edm::InputTag>("triggerbits"));
  prescaleTok       = consumes<pat::PackedTriggerPrescales>(iConfig.getParameter<edm::InputTag>("triggerPrescales"));
  triggerobjTok     = consumes<std::vector<pat::TriggerObjectStandAlone> >(iConfig.getParameter<edm::InputTag>("triggerobjects"));

  trackBuilderTok   = esConsumes(edm::ESInputTag("", "TransientTrackBuilder"));
  theBFieldTok      = esConsumes<MagneticField, IdealMagneticFieldRecord>();

  triggerPaths_     = iConfig.getParameter<std::vector<std::string> >("triggerPaths");
  hltProcess_       = iConfig.getUntrackedParameter<std::string>("HLTprocess", "HLT");

  MuonPtCut_               = iConfig.getParameter<double>("MuonPtCut");
  MuonEtaCut_              = iConfig.getParameter<double>("MuonEtaCut");
  MuonMinDimuonMass_       = iConfig.getParameter<double>("MinDimuonMass");
  MuonMaxDimuonMass_       = iConfig.getParameter<double>("MaxDimuonMass");
  DimuonVtxProbCut_        = iConfig.getParameter<double>("DimuonVtxProbCut");
  JpsiMassWindowBeforeFit_ = iConfig.getParameter<double>("JpsiMassWindowBeforeFit");
  JpsiMassWindowAfterFit_  = iConfig.getParameter<double>("JpsiMassWindowAfterFit");
  JpsiPtCut_               = iConfig.getParameter<double>("JpsiPtCut");
  PhiMassWindowBeforeFit_  = iConfig.getParameter<double>("PhiMassWindowBeforeFit");
  PhiMassWindowAfterFit_   = iConfig.getParameter<double>("PhiMassWindowAfterFit");
  KaonTrackPtCut_          = iConfig.getParameter<double>("KaonTrackPtCut");
  HadronTrackPtCut_        = iConfig.getParameter<double>("HadronTrackPtCut");
  HadronPairPtCut_         = iConfig.getParameter<double>("HadronPairPtCut");
  BsLowerMassCutBeforeFit_ = iConfig.getParameter<double>("BsLowerMassCutBeforeFit");
  BsUpperMassCutBeforeFit_ = iConfig.getParameter<double>("BsUpperMassCutBeforeFit");
  BdLowerMassCutBeforeFit_ = iConfig.getParameter<double>("BdLowerMassCutBeforeFit");
  BdUpperMassCutBeforeFit_ = iConfig.getParameter<double>("BdUpperMassCutBeforeFit");
  BuLowerMassCutBeforeFit_ = iConfig.getParameter<double>("BuLowerMassCutBeforeFit");
  BuUpperMassCutBeforeFit_ = iConfig.getParameter<double>("BuUpperMassCutBeforeFit");
  TrackIsoCone_            = iConfig.getParameter<double>("TrackIsoCone");
  muMVACut_                = iConfig.getParameter<double>("muMVACut");
  recoverLowPtMuons_       = iConfig.getParameter<bool>("recoverLowPtMuons");
  doHadronicCandidates_    = iConfig.getParameter<bool>("doHadronicCandidates");
  doNormalizationChannel_  = iConfig.getParameter<bool>("doNormalizationChannel");
  doControlChannel_        = iConfig.getParameter<bool>("doControlChannel");

  BdPDGMass_ = iConfig.getParameter<double>("BdPDGMass");
  BuPDGMass_ = iConfig.getParameter<double>("BpPDGMass");
  BsPDGMass_ = iConfig.getParameter<double>("BsPDGMass");
  LbPDGMass_ = iConfig.getParameter<double>("LbPDGMass");

  genXsec_ = kNoVal; genXsecErr_ = kNoVal;
  filterEff_ = 1.0;  filterEffErr_ = 0.0;
  lumiEquivalent_ = kNoVal; lumiEquivalentErr_ = kNoVal;
  event_counter_ = 0; dimuon_counter_ = 0;
  bkmm_counter_ = 0;  bkkmm_counter_ = 0; hh_counter_ = 0;
  defaultPVIndex_ = -1;
  bFieldZ_ = 0.;
  softMvaWarningIssued_ = false;

  // The output TFile and TTree are owned by this module, so it must not run
  // concurrently with anything else touching ROOT file-level global state.
  // The TFileService token is the conventional name for that resource; it is
  // just a scheduling tag, the service itself does not have to be configured.
  usesResource("TFileService");

  edm::LogInfo("BMMAnalyzer") << "Initializing B0 -> mu mu analyser - output file: " << outputFile_;
}

BMMAnalyzer::~BMMAnalyzer() {}

void BMMAnalyzer::beginJob() {
  bmmRootTree_ = new BMMRootTree();
  bmmRootTree_->createTree(outputFile_, triggerPaths_);
  muonMVAIDProducer_ = new MuonMVAID(theConfig_);
}

void BMMAnalyzer::beginRun(const edm::Run&, const edm::EventSetup&) {}

void BMMAnalyzer::endRun(const edm::Run& iRun, const edm::EventSetup&) {
  if (!isMCstudy_) return;
  edm::Handle<GenRunInfoProduct> genRunInfo;
  iRun.getByToken(generatorInfoTok, genRunInfo);
  if (!genRunInfo.isValid()) {
    edm::LogWarning("BMMAnalyzer") << "GenRunInfoProduct not found";
    return;
  }
  genXsec_    = genRunInfo->internalXSec().value();
  genXsecErr_ = genRunInfo->internalXSec().error();
}

void BMMAnalyzer::beginLuminosityBlock(const edm::LuminosityBlock&, const edm::EventSetup&) {}

void BMMAnalyzer::endLuminosityBlock(const edm::LuminosityBlock& iLumi, const edm::EventSetup&) {
  if (!isMCstudy_) return;
  edm::Handle<GenFilterInfo> genFilter;
  iLumi.getByToken(genFilterTok, genFilter);
  if (!genFilter.isValid()) return;
  filterEff_    = genFilter->filterEfficiency(-1);
  filterEffErr_ = genFilter->filterEfficiencyError(-1);
}

// ===========================================================================
//  per-event entry point
// ===========================================================================
void BMMAnalyzer::analyze(const edm::Event& iEvent, const edm::EventSetup& iSetup) {

  ++event_counter_;
  bmmRootTree_->resetEntries();
  defaultPVIndex_ = -1;

  edm::Handle<reco::BeamSpot> beamSpotHandle;
  iEvent.getByToken(vertexBeamSpotTok, beamSpotHandle);
  edm::Handle<std::vector<reco::Vertex> > recVtxs;
  iEvent.getByToken(primaryvertexTok, recVtxs);
  if (!beamSpotHandle.isValid()) return;
  if (!recVtxs.isValid() || recVtxs->empty()) return;

  const reco::BeamSpot&             beamSpot = *beamSpotHandle;
  const std::vector<reco::Vertex>&  vertices = *recVtxs;

  const auto& ttBuilder = iSetup.getData(trackBuilderTok);

  // Solenoid field along z at the origin, in tesla. Needed to know which way
  // each charge bends, hence which dimuon pairs are cowboys.
  const auto& bField = iSetup.getData(theBFieldTok);
  bFieldZ_ = bField.inTesla(GlobalPoint(0., 0., 0.)).z();

  edm::Handle<std::vector<pat::Muon> > allmuons;
  iEvent.getByToken(MuonTagTok, allmuons);
  edm::Handle<std::vector<pat::PackedCandidate> > pfCandidates;
  iEvent.getByToken(PFCandTagTok, pfCandidates);
  edm::Handle<std::vector<pat::PackedCandidate> > lostTracks;
  iEvent.getByToken(lostTrackTok, lostTracks);

  edm::Handle<edm::View<reco::GenParticle> > genParticles;
  if (isMCstudy_) iEvent.getByToken(genParticlesTok, genParticles);

  fillEventInfo(iEvent);
  fillBeamSpotAndVertices(beamSpot, vertices);

  // ---- preselected muons, each with the track it will be reconstructed
  //      with. The track is kept alongside the muon rather than fetched from
  //      mu.innerTrack() later on, because for a soft muon whose inner track
  //      was dropped by slimming it comes from a packedPFCandidate instead. ----
  std::vector<pat::Muon>          selectedMuons;
  std::vector<const reco::Track*> muonTracks;
  std::vector<int>                muonTrackSource;
  if (allmuons.isValid()) {
    for (const pat::Muon& mu : *allmuons) {
      if (!isGoodMuon(mu)) continue;
      int source = bmm::kMuTrackNone;
      const reco::Track* trk = resolveMuonTrack(mu, pfCandidates, source);
      if (!trk) continue;
      selectedMuons.push_back(mu);
      muonTracks.push_back(trk);
      muonTrackSource.push_back(source);
    }
  }
  bmmRootTree_->nmuons = (int)selectedMuons.size();

  // ---- charged tracks: packedPFCandidates, optionally extended by
  //      lostTracks (which recovers low-pT kaons for the normalization
  //      and hadronic channels) ----
  std::vector<const pat::PackedCandidate*> tracks;
  if (pfCandidates.isValid()) {
    for (const pat::PackedCandidate& cand : *pfCandidates)
      if (isGoodTrack(cand)) tracks.push_back(&cand);
  }
  if (lostTracks.isValid()) {
    for (const pat::PackedCandidate& cand : *lostTracks)
      if (isGoodTrack(cand)) tracks.push_back(&cand);
  }
  bmmRootTree_->ntracks = (int)tracks.size();

  // ---- Run3 soft-muon MVA, one value per selected muon, same ordering ----
  // The pat::Muon collection is passed through as-is. It must NOT be sliced
  // to std::vector<reco::Muon>: that discards the tracks embedded in the
  // pat::Muon and leaves only the reco::Muon TrackRefs, which point into the
  // AOD track collections and are unresolvable in MINIAOD.
  std::vector<float> softMva;
  if (muonMVAIDProducer_ && !selectedMuons.empty()) {
    try {
      softMva = muonMVAIDProducer_->produce(selectedMuons);
    } catch (const std::exception& e) {
      // cms::Exception (a missing product) and anything the booster throws.
      if (!softMvaWarningIssued_) {
        edm::LogWarning("BMMAnalyzer")
            << "soft muon MVA unavailable, mu_softMva will be unset: " << e.what();
        softMvaWarningIssued_ = true;
      }
      softMva.clear();
    }
  }
  if (softMva.size() != selectedMuons.size()) softMva.assign(selectedMuons.size(), kNoVal);

  fillTriggerInfo(iEvent, selectedMuons);
  fillMuons(iEvent, selectedMuons, muonTracks, muonTrackSource, softMva,
            beamSpot, vertices, ttBuilder, genParticles);

  if (isMCstudy_ && genParticles.isValid()) fillMCInfo(genParticles);

  buildDimuonCandidates(iEvent, selectedMuons, muonTracks, tracks,
                        beamSpot, vertices, ttBuilder, genParticles);

  if (doHadronicCandidates_)
    buildHadronicCandidates(tracks, selectedMuons, softMva, beamSpot, vertices, ttBuilder, genParticles);

  bmmRootTree_->fill();
}

// ===========================================================================
//  event, beamspot, vertices
// ===========================================================================
void BMMAnalyzer::fillEventInfo(const edm::Event& iEvent) {
  bmmRootTree_->run   = iEvent.id().run();
  bmmRootTree_->event = (ULong64_t)iEvent.id().event();
  bmmRootTree_->lumi  = iEvent.luminosityBlock();

  if (!isMCstudy_) return;

  edm::Handle<edm::View<PileupSummaryInfo> > PUinfo;
  iEvent.getByToken(PUInfoTok, PUinfo);
  if (PUinfo.isValid()) {
    for (const PileupSummaryInfo& pvi : *PUinfo) {
      if (pvi.getBunchCrossing() != 0) continue;
      bmmRootTree_->pu_ninteraction     = pvi.getPU_NumInteractions();
      bmmRootTree_->pu_ntrueinteraction = pvi.getTrueNumInteractions();
    }
  }

  edm::Handle<GenEventInfoProduct> genEventInfo;
  iEvent.getByToken(genEventInfoTok, genEventInfo);
  if (genEventInfo.isValid()) bmmRootTree_->genWeight = genEventInfo->weight();
}

void BMMAnalyzer::fillBeamSpotAndVertices(const reco::BeamSpot& bs,
                                          const std::vector<reco::Vertex>& vertices) {
  BSx = bs.x0();  BSy = bs.y0();  BSz = bs.z0();
  BSdx = bs.x0Error(); BSdy = bs.y0Error(); BSdz = bs.z0Error();
  BSdxdz = bs.dxdz();  BSdydz = bs.dydz();

  bmmRootTree_->BSx = BSx;   bmmRootTree_->BSy = BSy;   bmmRootTree_->BSz = BSz;
  bmmRootTree_->BSdx = BSdx; bmmRootTree_->BSdy = BSdy; bmmRootTree_->BSdz = BSdz;
  bmmRootTree_->BSdxdz = BSdxdz; bmmRootTree_->BSdydz = BSdydz;
  bmmRootTree_->BSsigmaZ = bs.sigmaZ();
  bmmRootTree_->BSdsigmaZ = bs.sigmaZ0Error();
  bmmRootTree_->BSwidthX = bs.BeamWidthX();
  bmmRootTree_->BSwidthY = bs.BeamWidthY();

  bmmRootTree_->npv = (int)vertices.size();
  for (const reco::Vertex& v : vertices) {
    if (v.isFake()) continue;
    double sumpt2 = 0.;
    for (auto trk = v.tracks_begin(); trk != v.tracks_end(); ++trk)
      sumpt2 += (*trk)->pt() * (*trk)->pt();
    bmmRootTree_->pv_x.push_back(v.x());
    bmmRootTree_->pv_y.push_back(v.y());
    bmmRootTree_->pv_z.push_back(v.z());
    bmmRootTree_->pv_zerr.push_back(v.zError());
    bmmRootTree_->pv_ndof.push_back(v.ndof());
    bmmRootTree_->pv_chi2.push_back(v.chi2());
    bmmRootTree_->pv_ntrk.push_back(v.nTracks());
    bmmRootTree_->pv_sumpt2.push_back(sumpt2);
  }

  defaultPVIndex_ = bestPVbySumPt2(vertices);
  if (defaultPVIndex_ >= 0) {
    const reco::Vertex& pv = vertices[defaultPVIndex_];
    bmmRootTree_->isPV = 1;
    bmmRootTree_->isBS = 0;
    PVx = pv.x(); PVy = pv.y(); PVz = pv.z();
    PVerrx = pv.xError(); PVerry = pv.yError(); PVerrz = pv.zError();
    bmmRootTree_->PVndof    = pv.ndof();
    bmmRootTree_->PVchi2    = pv.chi2();
    bmmRootTree_->PVntracks = pv.nTracks();
    double sumpt2 = 0.;
    for (auto trk = pv.tracks_begin(); trk != pv.tracks_end(); ++trk)
      sumpt2 += (*trk)->pt() * (*trk)->pt();
    bmmRootTree_->PVsumpt2 = sumpt2;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        bmmRootTree_->PVcovariance[3 * i + j] = pv.covariance(i, j);
  } else {
    // No usable primary vertex: fall back to the beam spot, as in
    // BsToJpsiPhiAnalysis. Candidates built in this event carry isBS = 1.
    bmmRootTree_->isPV = 0;
    bmmRootTree_->isBS = 1;
    PVx = BSx; PVy = BSy; PVz = BSz;
    PVerrx = BSdx; PVerry = BSdy; PVerrz = BSdz;
  }
  bmmRootTree_->PVx = PVx; bmmRootTree_->PVy = PVy; bmmRootTree_->PVz = PVz;
  bmmRootTree_->PVerrx = PVerrx; bmmRootTree_->PVerry = PVerry; bmmRootTree_->PVerrz = PVerrz;
}

int BMMAnalyzer::bestPVbySumPt2(const std::vector<reco::Vertex>& vertices) const {
  int    best = -1;
  double bestSum = -1.;
  for (size_t i = 0; i < vertices.size(); ++i) {
    const reco::Vertex& v = vertices[i];
    if (v.isFake() || v.ndof() < 4. || fabs(v.z()) > 25. || v.position().rho() > 2.) continue;
    double sumpt2 = 0.;
    for (auto trk = v.tracks_begin(); trk != v.tracks_end(); ++trk)
      sumpt2 += (*trk)->pt() * (*trk)->pt();
    if (sumpt2 > bestSum) { bestSum = sumpt2; best = (int)i; }
  }
  return best;
}

int BMMAnalyzer::bestPVbyClosestZ(const std::vector<reco::Vertex>& vertices, double svz) const {
  int    best = -1;
  double bestDist = 1e9;
  for (size_t i = 0; i < vertices.size(); ++i) {
    if (vertices[i].isFake()) continue;
    const double d = fabs(svz - vertices[i].z());
    if (d < bestDist) { bestDist = d; best = (int)i; }
  }
  return best;
}

int BMMAnalyzer::bestPVbyPointingAngle(const std::vector<reco::Vertex>& vertices,
                                       const GlobalPoint& sv, const GlobalVector& p) const {
  int    best = -1;
  double bestDist = 1e9;
  const double pmag = p.mag();
  if (pmag <= 0.) return best;
  for (size_t i = 0; i < vertices.size(); ++i) {
    const reco::Vertex& v = vertices[i];
    if (v.isFake()) continue;
    const double dx = sv.x() - v.x();
    const double dy = sv.y() - v.y();
    const double dz = sv.z() - v.z();
    const double len = sqrt(dx * dx + dy * dy + dz * dz);
    if (len <= 0.) continue;
    const double cosTheta = (dx * p.x() + dy * p.y() + dz * p.z()) / (pmag * len);
    const double dist = 1. - cosTheta;
    if (dist < bestDist) { bestDist = dist; best = (int)i; }
  }
  return best;
}

double BMMAnalyzer::minChi2ToAnyPV(const reco::TransientTrack& tt,
                                   const std::vector<reco::Vertex>& vertices) const {
  double best = kNoVal;
  for (const reco::Vertex& v : vertices) {
    if (v.isFake()) continue;
    std::pair<bool, Measurement1D> ip = IPTools::absoluteImpactParameter3D(tt, v);
    if (!ip.first || ip.second.error() <= 0.) continue;
    const double sig = ip.second.value() / ip.second.error();
    const double chi2 = sig * sig;
    if (best == kNoVal || chi2 < best) best = chi2;
  }
  return best;
}

// ===========================================================================
//  trigger (MINIAOD)
//
//  trigger::TriggerEvent does not exist in MINIAOD. Path and filter
//  membership is carried by each pat::TriggerObjectStandAlone and has to be
//  unpacked first; the object is const in the collection, so we work on a
//  copy. A muon is considered matched to a path when it is within dR < 0.1
//  of an object that fired that path's last L3 filter.
// ===========================================================================
void BMMAnalyzer::fillTriggerInfo(const edm::Event& iEvent,
                                  const std::vector<pat::Muon>& selectedMuons) {

  // The per-muon match vectors must stay index-parallel to the mu_ block,
  // whatever happens below, so they are filled with zeros up front and
  // overwritten only if the matching can actually be done.
  auto fillNoMatches = [&]() {
    for (const std::string& base : triggerPaths_)
      for (size_t i = 0; i < selectedMuons.size(); ++i)
        bmmRootTree_->pushTriggerMatch(base, 0);
  };

  edm::Handle<edm::TriggerResults> triggerBits;
  iEvent.getByToken(triggerbitsTok, triggerBits);
  if (!triggerBits.isValid()) { fillNoMatches(); return; }

  const edm::TriggerNames& triggerNames = iEvent.triggerNames(*triggerBits);

  // Resolve each configured base path to the versioned name in this menu.
  std::map<std::string, unsigned int> resolved;
  for (const std::string& base : triggerPaths_) {
    for (unsigned int i = 0; i < triggerBits->size(); ++i) {
      const std::string& name = triggerNames.triggerName(i);
      // Anchor on "_v" so that e.g. HLT_DoubleMu4_3_LowMass does not match
      // inside HLT_DoubleMu4_LowMass_Displaced.
      if (name.compare(0, base.size(), base) == 0 &&
          name.size() > base.size() + 1 &&
          name.compare(base.size(), 2, "_v") == 0) {
        resolved[base] = i;
        break;
      }
    }
  }

  edm::Handle<pat::PackedTriggerPrescales> triggerPrescales;
  iEvent.getByToken(prescaleTok, triggerPrescales);

  for (const auto& kv : resolved) {
    bmmRootTree_->setTriggerBit(kv.first, triggerBits->accept(kv.second) ? 1 : 0);
    if (triggerPrescales.isValid())
      bmmRootTree_->setTriggerPrescale(kv.first,
                                       triggerPrescales->getPrescaleForIndex<double>(kv.second));
  }
  // Paths absent from this menu keep the reset value, which is how a
  // downstream fit can tell "did not fire" from "not in the menu".

  edm::Handle<std::vector<pat::TriggerObjectStandAlone> > triggerObjects;
  iEvent.getByToken(triggerobjTok, triggerObjects);
  if (!triggerObjects.isValid()) { fillNoMatches(); return; }

  std::vector<pat::TriggerObjectStandAlone> unpacked;
  unpacked.reserve(triggerObjects->size());
  for (pat::TriggerObjectStandAlone obj : *triggerObjects) {
    obj.unpackPathNames(triggerNames);
    obj.unpackFilterLabels(iEvent, *triggerBits);
    unpacked.push_back(obj);
  }

  for (const std::string& base : triggerPaths_) {
    const std::string pattern = base + "_v*";
    for (const pat::Muon& mu : selectedMuons) {
      int matched = 0;
      for (const pat::TriggerObjectStandAlone& obj : unpacked) {
        if (reco::deltaR(mu.eta(), mu.phi(), obj.eta(), obj.phi()) > 0.1) continue;
        // pathLastFilterAccepted = false, pathL3FilterAccepted = true
        if (obj.hasPathName(pattern, false, true)) { matched = 1; break; }
      }
      bmmRootTree_->pushTriggerMatch(base, matched);
    }
  }
}

// ===========================================================================
//  muons
// ===========================================================================
// Kinematics and muon type only. Whether a usable track exists is decided by
// resolveMuonTrack, so that a soft muon whose inner track was dropped by
// slimming is not thrown away before the packedPFCandidate recovery is tried.
bool BMMAnalyzer::isGoodMuon(const pat::Muon& mu) const {
  if (!(mu.isGlobalMuon() || mu.isTrackerMuon())) return false;
  if (mu.pt() < MuonPtCut_) return false;
  if (fabs(mu.eta()) > MuonEtaCut_) return false;
  return true;
}

// ---------------------------------------------------------------------------
//  Muon track resolution, in order of decreasing precision:
//
//   1. the inner track embedded in the pat::Muon. Full precision, full
//      covariance. Present for the large majority of muons.
//
//   2. the pseudoTrack of the packedPFCandidate the muon is linked to, for
//      muons whose inner track slimming dropped (soft, non-global). The
//      parameters are unpacked from a compressed representation and the
//      covariance is the reduced one MINIAOD stores, so the track is usable
//      for vertexing but not equivalent to (1).
//
//   3. the pseudoTrack of the closest packedPFCandidate reconstructed under
//      the muon hypothesis, for muons that carry no source-candidate link.
//
//  Cases (2) and (3) exist because that population is exactly where the
//  B0 -> mu mu signal sits; dropping it costs real efficiency. They are
//  flagged in mu_trackSource so their degraded resolution can be measured
//  rather than assumed, and the whole recovery can be switched off with
//  recoverLowPtMuons for a systematic check.
// ---------------------------------------------------------------------------
const reco::Track* BMMAnalyzer::resolveMuonTrack(
    const pat::Muon& mu,
    const edm::Handle<std::vector<pat::PackedCandidate> >& pfCandidates,
    int& source) const {

  source = bmm::kMuTrackNone;

  if (usableTrackRef(mu.innerTrack())) {
    source = bmm::kMuTrackInner;
    return mu.innerTrack().get();
  }

  if (!recoverLowPtMuons_) return nullptr;

  // (2) the candidate this muon was built from
  for (size_t i = 0; i < mu.numberOfSourceCandidatePtrs(); ++i) {
    const reco::CandidatePtr ptr = mu.sourceCandidatePtr(i);
    if (ptr.isNull() || !ptr.isAvailable()) continue;
    const pat::PackedCandidate* pf = dynamic_cast<const pat::PackedCandidate*>(ptr.get());
    if (!pf || !pf->hasTrackDetails()) continue;
    source = bmm::kMuTrackPFLinked;
    // pseudoTrack() is cached inside the candidate, which lives in the event
    // product, so the pointer stays valid for the rest of the event.
    return &pf->pseudoTrack();
  }

  // (3) closest packedPFCandidate with the muon hypothesis
  if (!pfCandidates.isValid()) return nullptr;
  const pat::PackedCandidate* best = nullptr;
  double bestDR = 0.01;
  for (const pat::PackedCandidate& cand : *pfCandidates) {
    if (abs(cand.pdgId()) != 13) continue;
    if (cand.charge() != mu.charge()) continue;
    if (!cand.hasTrackDetails()) continue;
    if (fabs(cand.pt() - mu.pt()) > 0.1 * mu.pt()) continue;
    const double dR = reco::deltaR(mu.eta(), mu.phi(), cand.eta(), cand.phi());
    if (dR < bestDR) { bestDR = dR; best = &cand; }
  }
  if (best) {
    source = bmm::kMuTrackPFMatched;
    return &best->pseudoTrack();
  }
  return nullptr;
}

void BMMAnalyzer::fillMuons(const edm::Event&,
                            const std::vector<pat::Muon>& selectedMuons,
                            const std::vector<const reco::Track*>& muonTracks,
                            const std::vector<int>& muonTrackSource,
                            const std::vector<float>& softMva,
                            const reco::BeamSpot& bs,
                            const std::vector<reco::Vertex>& vertices,
                            const TransientTrackBuilder& ttBuilder,
                            const edm::Handle<edm::View<reco::GenParticle> >& genParticles) {

  const bool hasPV = (defaultPVIndex_ >= 0);
  const reco::Vertex dummyPV;
  const reco::Vertex& pv = hasPV ? vertices[defaultPVIndex_] : dummyPV;

  for (size_t i = 0; i < selectedMuons.size(); ++i) {
    const pat::Muon&   mu  = selectedMuons[i];
    const reco::Track* trk = muonTracks[i];

    // muon::isSoftMuon / isMediumMuon dereference innerTrack() internally, so
    // they must not be called for a muon whose inner track was dropped; those
    // muons get 0 rather than a value that would be a lie.
    const bool hasInner = usableTrackRef(mu.innerTrack());

    bmmRootTree_->mu_pt.push_back(mu.pt());
    bmmRootTree_->mu_eta.push_back(mu.eta());
    bmmRootTree_->mu_phi.push_back(mu.phi());
    bmmRootTree_->mu_charge.push_back(mu.charge());
    bmmRootTree_->mu_trackSource.push_back(muonTrackSource[i]);

    bmmRootTree_->mu_isGlobal.push_back(mu.isGlobalMuon());
    bmmRootTree_->mu_isTracker.push_back(mu.isTrackerMuon());
    bmmRootTree_->mu_isPF.push_back(mu.isPFMuon());
    bmmRootTree_->mu_isStandAlone.push_back(mu.isStandAloneMuon());
    bmmRootTree_->mu_isLoose.push_back(muon::isLooseMuon(mu));
    bmmRootTree_->mu_isMedium.push_back(hasInner ? muon::isMediumMuon(mu) : 0);
    bmmRootTree_->mu_isSoft.push_back((hasPV && hasInner) ? muon::isSoftMuon(mu, pv) : 0);
    bmmRootTree_->mu_isTight.push_back((hasPV && hasInner) ? muon::isTightMuon(mu, pv) : 0);
    bmmRootTree_->mu_softCutBasedId.push_back(mu.passed(reco::Muon::SoftCutBasedId));

    const float mva = (i < softMva.size()) ? softMva[i] : kNoVal;
    bmmRootTree_->mu_softMva.push_back(mva);
    bmmRootTree_->mu_softMvaPass.push_back((mva > muMVACut_) ? 1 : 0);

    bmmRootTree_->mu_trkNormChi2.push_back(trk->normalizedChi2());
    bmmRootTree_->mu_glbNormChi2.push_back(
        usableTrackRef(mu.globalTrack()) ? mu.globalTrack()->normalizedChi2() : kNoVal);
    bmmRootTree_->mu_nPixHit.push_back(trk->hitPattern().numberOfValidPixelHits());
    bmmRootTree_->mu_nTrkLayer.push_back(trk->hitPattern().trackerLayersWithMeasurement());
    bmmRootTree_->mu_nValidTrkHit.push_back(trk->hitPattern().numberOfValidTrackerHits());
    bmmRootTree_->mu_nMuonHit.push_back(
        usableTrackRef(mu.globalTrack()) ? mu.globalTrack()->hitPattern().numberOfValidMuonHits() : 0);
    bmmRootTree_->mu_nMatchedStation.push_back(mu.numberOfMatchedStations());
    bmmRootTree_->mu_nLostHitsInner.push_back(
        trk->hitPattern().numberOfLostTrackerHits(reco::HitPattern::MISSING_INNER_HITS));
    bmmRootTree_->mu_nLostHitsOuter.push_back(
        trk->hitPattern().numberOfLostTrackerHits(reco::HitPattern::MISSING_OUTER_HITS));
    bmmRootTree_->mu_highPurity.push_back(trk->quality(reco::Track::highPurity));
    bmmRootTree_->mu_segComp.push_back(muon::segmentCompatibility(mu));
    bmmRootTree_->mu_trkKink.push_back(mu.combinedQuality().trkKink);
    bmmRootTree_->mu_glbTrackProb.push_back(mu.combinedQuality().glbTrackProbability);
    bmmRootTree_->mu_trkValidFrac.push_back(trk->validFraction());
    bmmRootTree_->mu_chi2LocalPosition.push_back(mu.combinedQuality().chi2LocalPosition);

    const double dxy    = hasPV ? trk->dxy(pv.position()) : kNoVal;
    const double dxyErr = trk->dxyError();
    const double dz     = hasPV ? trk->dz(pv.position()) : kNoVal;
    const double dzErr  = trk->dzError();
    bmmRootTree_->mu_dxy.push_back(dxy);
    bmmRootTree_->mu_dxyErr.push_back(dxyErr);
    bmmRootTree_->mu_dxySig.push_back(hasPV ? safeDiv(fabs(dxy), dxyErr) : kNoVal);
    bmmRootTree_->mu_dz.push_back(dz);
    bmmRootTree_->mu_dzErr.push_back(dzErr);
    bmmRootTree_->mu_dzSig.push_back(hasPV ? safeDiv(fabs(dz), dzErr) : kNoVal);

    const double dxyBS = trk->dxy(bs);
    bmmRootTree_->mu_dxyBS.push_back(dxyBS);
    bmmRootTree_->mu_dxyBSSig.push_back(safeDiv(fabs(dxyBS), dxyErr));

    const reco::TransientTrack muTT = ttBuilder.build(*trk);
    if (hasPV) {
      std::pair<bool, Measurement1D> ip3d = IPTools::absoluteImpactParameter3D(muTT, pv);
      if (ip3d.first) {
        bmmRootTree_->mu_ip3d.push_back(ip3d.second.value());
        bmmRootTree_->mu_ip3dErr.push_back(ip3d.second.error());
        bmmRootTree_->mu_ip3dSig.push_back(safeDiv(ip3d.second.value(), ip3d.second.error()));
      } else {
        bmmRootTree_->mu_ip3d.push_back(kNoVal);
        bmmRootTree_->mu_ip3dErr.push_back(kNoVal);
        bmmRootTree_->mu_ip3dSig.push_back(kNoVal);
      }
    } else {
      bmmRootTree_->mu_ip3d.push_back(kNoVal);
      bmmRootTree_->mu_ip3dErr.push_back(kNoVal);
      bmmRootTree_->mu_ip3dSig.push_back(kNoVal);
    }
    bmmRootTree_->mu_minChi2AnyPV.push_back(minChi2ToAnyPV(muTT, vertices));

    const reco::MuonPFIsolation& iso03 = mu.pfIsolationR03();
    const reco::MuonPFIsolation& iso04 = mu.pfIsolationR04();
    bmmRootTree_->mu_pfIsoChg03.push_back(iso03.sumChargedHadronPt);
    bmmRootTree_->mu_pfIsoNeu03.push_back(iso03.sumNeutralHadronEt);
    bmmRootTree_->mu_pfIsoPho03.push_back(iso03.sumPhotonEt);
    bmmRootTree_->mu_pfIsoPU03.push_back(iso03.sumPUPt);
    {
      const double neutral03 = std::max(0., iso03.sumNeutralHadronEt + iso03.sumPhotonEt - 0.5 * iso03.sumPUPt);
      const double neutral04 = std::max(0., iso04.sumNeutralHadronEt + iso04.sumPhotonEt - 0.5 * iso04.sumPUPt);
      bmmRootTree_->mu_pfRelIso03.push_back(safeDiv(iso03.sumChargedHadronPt + neutral03, mu.pt()));
      bmmRootTree_->mu_pfRelIso04.push_back(safeDiv(iso04.sumChargedHadronPt + neutral04, mu.pt()));
    }
    bmmRootTree_->mu_trkRelIso.push_back(safeDiv(mu.isolationR03().sumPt, mu.pt()));

    // ---- generator information ----
    int genPdgId = 0, genMomId = 0, genGMomId = 0;
    float genPt = kNoVal, genEta = kNoVal, genPhi = kNoVal;
    if (isMCstudy_ && genParticles.isValid()) {
      const reco::Candidate* gp = genMatchTrack(mu, genParticles);
      if (gp) {
        genPdgId = gp->pdgId();
        genPt = gp->pt(); genEta = gp->eta(); genPhi = gp->phi();
        const reco::Candidate* mom = gp->numberOfMothers() ? gp->mother(0) : nullptr;
        if (mom) {
          genMomId = mom->pdgId();
          const reco::Candidate* gmom = mom->numberOfMothers() ? mom->mother(0) : nullptr;
          if (gmom) genGMomId = gmom->pdgId();
        }
      }
    }
    bmmRootTree_->mu_gen_pdgId.push_back(genPdgId);
    bmmRootTree_->mu_gen_momPdgId.push_back(genMomId);
    bmmRootTree_->mu_gen_gmomPdgId.push_back(genGMomId);
    bmmRootTree_->mu_gen_pt.push_back(genPt);
    bmmRootTree_->mu_gen_eta.push_back(genEta);
    bmmRootTree_->mu_gen_phi.push_back(genPhi);

    if (isMCstudy_) {
      bmmRootTree_->mu_simType.push_back((int)mu.simType());
      bmmRootTree_->mu_simExtType.push_back((int)mu.simExtType());
      bmmRootTree_->mu_simPdgId.push_back(mu.simPdgId());
      bmmRootTree_->mu_simMotherPdgId.push_back(mu.simMotherPdgId());
      bmmRootTree_->mu_mcCode.push_back(FindMuonMCCode(mu, genParticles));
      bmmRootTree_->mu_mcSimpleCode.push_back(FindMuonMCSimpleCode(mu, genParticles));
      bmmRootTree_->mu_ancestorPdgId.push_back(FindMuonAncestor(mu, genParticles));
    } else {
      bmmRootTree_->mu_simType.push_back(0);
      bmmRootTree_->mu_simExtType.push_back(0);
      bmmRootTree_->mu_simPdgId.push_back(0);
      bmmRootTree_->mu_simMotherPdgId.push_back(0);
      bmmRootTree_->mu_mcCode.push_back(0);
      bmmRootTree_->mu_mcSimpleCode.push_back(0);
      bmmRootTree_->mu_ancestorPdgId.push_back(0);
    }
  }
}

// ===========================================================================
//  tracks
// ===========================================================================
bool BMMAnalyzer::isGoodTrack(const pat::PackedCandidate& cand) const {
  if (cand.charge() == 0) return false;
  if (!cand.hasTrackDetails()) return false;
  if (cand.pt() < HadronTrackPtCut_) return false;
  if (fabs(cand.eta()) > 2.5) return false;
  const reco::Track& trk = cand.pseudoTrack();
  if (!trk.quality(reco::Track::highPurity)) return false;
  if (trk.hitPattern().trackerLayersWithMeasurement() < 5) return false;
  return true;
}

int BMMAnalyzer::matchTrackToMuon(const pat::PackedCandidate& cand,
                                  const std::vector<pat::Muon>& muons) const {
  for (size_t i = 0; i < muons.size(); ++i) {
    const pat::Muon& mu = muons[i];
    if (mu.charge() != cand.charge()) continue;
    if (reco::deltaR(mu.eta(), mu.phi(), cand.eta(), cand.phi()) > 0.01) continue;
    if (fabs(mu.pt() - cand.pt()) > 0.05 * cand.pt()) continue;
    return (int)i;
  }
  return -1;
}

double BMMAnalyzer::twoTrackDOCA(const reco::TransientTrack& t1,
                                 const reco::TransientTrack& t2) const {
  ClosestApproachInRPhi cApp;
  cApp.calculate(t1.initialFreeState(), t2.initialFreeState());
  if (!cApp.status()) return kNoVal;
  return cApp.distance();
}

// ---------------------------------------------------------------------------
//  Cowboy / seagull classification of an opposite-sign dimuon.
//
//  In a field B = B_z zhat the Lorentz force on a charge q moving in the
//  transverse plane is F = q v x B, so for B_z > 0 a positive particle turns
//  clockwise (decreasing phi) as it moves outwards and a negative particle
//  turns counter-clockwise. The pair therefore converges -- the muons bend
//  towards each other, a cowboy -- when the mu+ starts counter-clockwise of
//  the mu-, i.e. when
//
//      dphi = phi(mu+) - phi(mu-)   (wrapped into [-pi, pi])
//
//  is positive. Reversing the solenoid polarity swaps the two classes, so the
//  sign of B_z multiplies dphi rather than being assumed.
//
//  The binary flag is kept for slicing the sample, but dphiSigned is the
//  variable to give a classifier: the pathologies of the cowboy topology
//  (vertex resolution, L1 seed ghosting) turn on gradually as the pair
//  closes, they do not switch at dphi = 0.
// ---------------------------------------------------------------------------
bmm::DimuonTopologyInfo BMMAnalyzer::classifyDimuonTopology(const pat::Muon& mu1,
                                                            const pat::Muon& mu2,
                                                            double bFieldZ) const {
  bmm::DimuonTopologyInfo t;

  const pat::Muon& muPlus  = (mu1.charge() > 0) ? mu1 : mu2;
  const pat::Muon& muMinus = (mu1.charge() > 0) ? mu2 : mu1;

  const double dphi = reco::deltaPhi(muPlus.phi(), muMinus.phi());

  t.dphiAbs = fabs(dphi);
  t.deta    = mu1.eta() - mu2.eta();
  t.dr      = reco::deltaR(mu1.eta(), mu1.phi(), mu2.eta(), mu2.phi());

  TLorentzVector p1, p2;
  p1.SetPtEtaPhiM(mu1.pt(), mu1.eta(), mu1.phi(), nominalMuonMass);
  p2.SetPtEtaPhiM(mu2.pt(), mu2.eta(), mu2.phi(), nominalMuonMass);

  t.openingAngle = p1.Vect().Angle(p2.Vect());

  const double ptSum = mu1.pt() + mu2.pt();
  if (ptSum > 0.) t.ptAsym = fabs(mu1.pt() - mu2.pt()) / ptSum;

  // Helicity angle of the mu+ in the dimuon rest frame, measured against the
  // dimuon flight direction in the lab. Flat for the two-body decay of a
  // pseudoscalar, structured for the resonant and semileptonic backgrounds.
  {
    const TLorentzVector pmm = p1 + p2;
    if (pmm.E() > 0. && pmm.Vect().Mag() > 0.) {
      TLorentzVector pPlus = (mu1.charge() > 0) ? p1 : p2;
      pPlus.Boost(-pmm.BoostVector());
      if (pPlus.Vect().Mag() > 0.)
        t.cosThetaStar = pPlus.Vect().Unit().Dot(pmm.Vect().Unit());
    }
  }

  // Below ~0.1 T (field off, or a special low-field run) the bending sense is
  // not defined and the pair must not be assigned to either class.
  if (fabs(bFieldZ) < 0.1) {
    t.category    = bmm::kTopoUnclassified;
    t.dphiSigned  = kNoVal;
    return t;
  }

  t.dphiSigned = dphi * ((bFieldZ > 0.) ? 1. : -1.);
  t.category   = (t.dphiSigned > 0.) ? bmm::kCowboy : bmm::kSeagull;
  return t;
}

// ===========================================================================
//  shared topological observables
// ===========================================================================
bmm::VertexObservables BMMAnalyzer::computeVertexObservables(const KinematicConstrainedFit& fit,
                                                             const reco::Vertex& pv,
                                                             double pdgMass) const {
  bmm::VertexObservables o;
  if (!fit.isValid()) return o;

  const GlobalPoint  sv  = fit.getVertexPosition();
  const GlobalVector p   = fit.getBhadronMomentum();
  const double       pmag = p.mag();
  const double       ptmag = sqrt(p.x() * p.x() + p.y() * p.y());
  if (pmag <= 0. || ptmag <= 0.) return o;

  const double dx = sv.x() - pv.x();
  const double dy = sv.y() - pv.y();
  const double dz = sv.z() - pv.z();
  const double lxy = sqrt(dx * dx + dy * dy);
  const double l3d = sqrt(dx * dx + dy * dy + dz * dz);
  if (l3d <= 0.) return o;

  VertexDistanceXY dXY;
  VertexDistance3D d3D;
  const GlobalPoint pvPos(pv.x(), pv.y(), pv.z());
  const GlobalError pvErr = pv.covariance();
  const GlobalError svErr = fit.getVertex()->error();
  const Measurement1D distXY = dXY.distance(VertexState(sv, svErr), VertexState(pvPos, pvErr));
  const Measurement1D dist3D = d3D.distance(VertexState(sv, svErr), VertexState(pvPos, pvErr));

  o.lxy    = lxy;
  o.lxyErr = distXY.error();
  o.slxy   = safeDiv(lxy, distXY.error());
  o.l3d    = l3d;
  o.l3dErr = dist3D.error();
  o.sl3d   = safeDiv(l3d, dist3D.error());

  o.cosAlpha   = (dx * p.x() + dy * p.y() + dz * p.z()) / (pmag * l3d);
  o.cosAlpha   = std::max(-1.f, std::min(1.f, o.cosAlpha));
  o.alpha      = acos(o.cosAlpha);
  o.cosAlpha2D = (dx * p.x() + dy * p.y()) / (ptmag * lxy);
  o.cosAlpha2D = std::max(-1.f, std::min(1.f, o.cosAlpha2D));
  o.alpha2D    = acos(o.cosAlpha2D);

  // Error on the 3D pointing angle. The momentum direction is treated as
  // exact and only the PV + SV position covariance is propagated: alpha is
  // the transverse (to p) displacement divided by the flight length, so
  //   sigma_alpha = sqrt(e_perp^T (C_PV + C_SV) e_perp) / |dx| .
  {
    const double ux = p.x() / pmag, uy = p.y() / pmag, uz = p.z() / pmag;
    const double proj = dx * ux + dy * uy + dz * uz;
    double px_ = dx - proj * ux, py_ = dy - proj * uy, pz_ = dz - proj * uz;
    const double pnorm = sqrt(px_ * px_ + py_ * py_ + pz_ * pz_);
    double var = 0.;
    if (pnorm > 1e-9) {
      px_ /= pnorm; py_ /= pnorm; pz_ /= pnorm;
      const double e[3] = {px_, py_, pz_};
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          var += e[i] * (pv.covariance(i, j) + svErr.matrix()(i, j)) * e[j];
    } else {
      // Degenerate direction: use the mean positional variance instead.
      for (int i = 0; i < 3; ++i) var += (pv.covariance(i, i) + svErr.matrix()(i, i)) / 3.;
    }
    o.alphaErr = (var > 0.) ? sqrt(var) / l3d : kNoVal;
  }

  // ATLAS DeltaR_flight: the angular distance between the B momentum and the
  // flight vector, not between two positions -- so the pseudorapidity
  // difference is taken between p_B and dx.
  {
    const math::XYZVector flight(dx, dy, dz);
    const double deta = flight.eta() - p.eta();
    o.dRflight = sqrt(o.alpha2D * o.alpha2D + deta * deta);
  }

  // ATLAS chi2_{PV,DV xy}: dx_T^T Sigma^-1 dx_T with Sigma = C_PV + C_SV
  // restricted to the transverse plane.
  {
    const double c00 = pv.covariance(0, 0) + svErr.cxx();
    const double c01 = pv.covariance(0, 1) + svErr.cyx();
    const double c11 = pv.covariance(1, 1) + svErr.cyy();
    const double det = c00 * c11 - c01 * c01;
    if (fabs(det) > 1e-20) {
      const double i00 =  c11 / det;
      const double i01 = -c01 / det;
      const double i11 =  c00 / det;
      o.chi2PVSVxy = dx * (i00 * dx + i01 * dy) + dy * (i01 * dx + i11 * dy);
    }
  }

  o.ct2D = pdgMass * (dx * p.x() + dy * p.y()) / (ptmag * ptmag);
  o.ct3D = pdgMass * (dx * p.x() + dy * p.y() + dz * p.z()) / (pmag * pmag);

  // 3D impact parameter of the B candidate with respect to the PV. The
  // composite particle is turned back into a transient track for this;
  // that can fail for a pathological fit, hence the guard.
  try {
    const reco::TransientTrack bTT = fit.getBhadron()->refittedTransientTrack();
    std::pair<bool, Measurement1D> ip = IPTools::absoluteImpactParameter3D(bTT, pv);
    if (ip.first) {
      o.pvip    = ip.second.value();
      o.pvipErr = ip.second.error();
      o.spvip   = safeDiv(ip.second.value(), ip.second.error());
    }
  } catch (const std::exception& e) {
    edm::LogWarning("BMMAnalyzer") << "B candidate impact parameter failed: " << e.what();
  }

  o.valid = true;
  return o;
}

// Ported from BsToJpsiPhiAnalysis::CalculateCtErrvertex. The first term is
// the contribution of the vertex separation uncertainty, the second that of
// the transverse momentum through the SV covariance projected on the flight
// direction.
double BMMAnalyzer::CalculateCtErrvertex(const reco::Vertex& PV, const KinematicConstrainedFit& fit,
                                         const GlobalVector& Ptvec, double Bmass) const {
  if (!fit.isValid()) return kNoVal;

  VertexDistanceXY d;
  const GlobalPoint myPV(PV.x(), PV.y(), PV.z());
  const GlobalPoint mySV = fit.getVertexPosition();
  const GlobalError myPVErr = PV.covariance();
  const GlobalError mySVErr = fit.getVertex()->error();
  const Measurement1D VtxDist = d.distance(VertexState(mySV, mySVErr), VertexState(myPV, myPVErr));
  const double VtxDistErr = VtxDist.error();
  const double pt = sqrt(Ptvec.x() * Ptvec.x() + Ptvec.y() * Ptvec.y());
  if (pt == 0. || VtxDist.value() == 0.) return kNoVal;

  const double cosA = ((mySV.x() - PV.x()) * Ptvec.x() + (mySV.y() - PV.y()) * Ptvec.y()) /
                      (pt * VtxDist.value());

  TVector LengthVector(2);
  LengthVector(0) = mySV.x() - PV.x();
  LengthVector(1) = mySV.y() - PV.y();

  TMatrix SVcovariance2D = fit.getVertexCovariance2D();
  const double firstTerm2  = pow(Bmass * VtxDistErr * fabs(cosA) / pt, 2.);
  const double secondTerm2 = pow(Bmass * fabs(cosA) / (pt * pt), 2.) * SVcovariance2D.Similarity(LengthVector);
  return sqrt(firstTerm2 + secondTerm2);
}

double BMMAnalyzer::CalculateCtErrbeamspot(const reco::BeamSpot& bs, const KinematicConstrainedFit& fit,
                                           const GlobalVector& Ptvec, double Bmass) const {
  if (!fit.isValid()) return kNoVal;

  VertexDistanceXY d;
  const GlobalPoint myPV(bs.x0(), bs.y0(), bs.z0());
  const GlobalPoint mySV = fit.getVertexPosition();
  const GlobalError myPVErr = bs.covariance3D();
  const GlobalError mySVErr = fit.getVertex()->error();
  const Measurement1D VtxDist = d.distance(VertexState(mySV, mySVErr), VertexState(myPV, myPVErr));
  const double VtxDistErr = VtxDist.error();
  const double pt = sqrt(Ptvec.x() * Ptvec.x() + Ptvec.y() * Ptvec.y());
  if (pt == 0. || VtxDist.value() == 0.) return kNoVal;

  const double cosA = ((mySV.x() - bs.x0()) * Ptvec.x() + (mySV.y() - bs.y0()) * Ptvec.y()) /
                      (pt * VtxDist.value());

  TVector LengthVector(2);
  LengthVector(0) = mySV.x() - bs.x0();
  LengthVector(1) = mySV.y() - bs.y0();

  TMatrix SVcovariance2D = fit.getVertexCovariance2D();
  const double firstTerm2  = pow(Bmass * VtxDistErr * fabs(cosA) / pt, 2.);
  const double secondTerm2 = pow(Bmass * fabs(cosA) / (pt * pt), 2.) * SVcovariance2D.Similarity(LengthVector);
  return sqrt(firstTerm2 + secondTerm2);
}

// 3D proper decay length with the flight vector weighted by the inverse of
// the combined PV + SV covariance ("MPV" estimator, BsToJpsiPhiAnalysis).
void BMMAnalyzer::CalculateCtMPV(const reco::Vertex& PV, const KinematicConstrainedFit& fit,
                                 double Bmass, double& ct, double& ctErr) const {
  ct = kNoVal;
  ctErr = kNoVal;
  if (!fit.isValid()) return;

  const GlobalVector p = fit.getBhadronMomentum();
  const GlobalPoint sv = fit.getVertexPosition();

  AlgebraicMatrix31 pB;
  pB(0, 0) = p.x(); pB(1, 0) = p.y(); pB(2, 0) = p.z();
  AlgebraicMatrix13 pBT;
  pBT(0, 0) = p.x(); pBT(0, 1) = p.y(); pBT(0, 2) = p.z();

  AlgebraicMatrix31 lxyz;
  lxyz(0, 0) = sv.x() - PV.x();
  lxyz(1, 0) = sv.y() - PV.y();
  lxyz(2, 0) = sv.z() - PV.z();

  AlgebraicMatrix33 PVError(PV.error());
  AlgebraicMatrix33 SVError(fit.getVertex()->error().matrix());
  AlgebraicMatrix33 lxyzError = PVError + SVError;
  if (!lxyzError.Invert()) return;

  const AlgebraicMatrix11 a = pBT * lxyzError * pB;
  const AlgebraicMatrix11 b = pBT * lxyzError * lxyz;
  const double deno = a(0, 0);
  if (fabs(deno) < 1e-20) return;
  ct    = b(0, 0) * Bmass / deno;
  ctErr = Bmass / sqrt(deno);
}

// Largest vertex probability obtained by pairing a muon with any other track
// in the event. A partially reconstructed B -> mu mu X decay leaves such a
// track, so a high value flags exactly the background the mass sidebands
// cannot constrain.
double BMMAnalyzer::maxOtherVertexProb(const reco::TransientTrack& muTT,
                                       const std::vector<const pat::PackedCandidate*>& tracks,
                                       const std::vector<const reco::Track*>& veto,
                                       const TransientTrackBuilder& ttBuilder) const {
  double best = kNoVal;
  const double muEta = muTT.track().eta();
  const double muPhi = muTT.track().phi();
  const double muZ   = muTT.track().vz();

  for (const pat::PackedCandidate* cand : tracks) {
    const reco::Track& trk = cand->pseudoTrack();
    bool isVetoed = false;
    for (const reco::Track* v : veto)
      if (v && fabs(v->pt() - trk.pt()) < 1e-4 &&
          reco::deltaR(v->eta(), v->phi(), trk.eta(), trk.phi()) < 1e-4) { isVetoed = true; break; }
    if (isVetoed) continue;
    if (cand->pt() < 0.5) continue;
    if (fabs(trk.vz() - muZ) > 0.5) continue;
    if (reco::deltaR(muEta, muPhi, trk.eta(), trk.phi()) > 1.2) continue;

    std::vector<reco::TransientTrack> tt;
    tt.push_back(muTT);
    tt.push_back(ttBuilder.build(trk));
    KalmanVertexFitter kvf;
    TransientVertex vtx;
    try {
      vtx = kvf.vertex(tt);
    } catch (const std::exception&) {
      continue;
    }
    if (!vtx.isValid()) continue;
    const double prob = TMath::Prob(vtx.totalChiSquared(), (int)vtx.degreesOfFreedom());
    if (prob > best) best = prob;
  }
  return best;
}

// Isolation in the ATLAS I_dR sense, plus the additional-track observables
// (DOCA of the closest extra track to the decay vertex, and the extra-track
// multiplicities compatible with it).
bmm::IsolationObservables BMMAnalyzer::computeIsolation(
    const KinematicConstrainedFit& fit,
    const std::vector<const pat::PackedCandidate*>& tracks,
    const std::vector<const reco::Track*>& candTracks,
    const reco::Vertex& pv,
    const TransientTrackBuilder& ttBuilder) const {

  bmm::IsolationObservables iso;
  if (!fit.isValid()) return iso;

  const GlobalVector p = fit.getBhadronMomentum();
  const double bPt  = sqrt(p.x() * p.x() + p.y() * p.y());
  const double bEta = p.eta();
  const double bPhi = p.phi();
  if (bPt <= 0.) return iso;

  // The fitted decay vertex, seen as a reco::Vertex, so IPTools can be used
  // to measure how well an extra track points at it.
  const reco::Vertex svVertex = *fit.getVertex();

  double sumPt05 = 0., sumPt07 = 0.;
  double minDoca = 1e9;
  const double vetoDeltaR = 1e-4;

  for (const pat::PackedCandidate* cand : tracks) {
    const reco::Track& trk = cand->pseudoTrack();

    bool isCandTrack = false;
    for (const reco::Track* v : candTracks)
      if (v && fabs(v->pt() - trk.pt()) < 1e-4 &&
          reco::deltaR(v->eta(), v->phi(), trk.eta(), trk.phi()) < vetoDeltaR) { isCandTrack = true; break; }
    if (isCandTrack) continue;
    if (cand->pt() < 0.5) continue;

    // "matched to the same PV as the candidate", expressed as a plain dz
    // requirement rather than through pat::PackedCandidate::fromPV, so that
    // the variable does not depend on which PV index was chosen.
    if (fabs(trk.dz(pv.position())) > 0.5) continue;

    const double dR = reco::deltaR(bEta, bPhi, trk.eta(), trk.phi());
    if (dR < 0.5) sumPt05 += cand->pt();
    if (dR < TrackIsoCone_) sumPt07 += cand->pt();

    const reco::TransientTrack tt = ttBuilder.build(trk);
    std::pair<bool, Measurement1D> ip = IPTools::absoluteImpactParameter3D(tt, svVertex);
    if (!ip.first) continue;
    const double doca = ip.second.value();
    if (doca < minDoca) minDoca = doca;
    if (doca < 0.03) ++iso.closetrk;
    if (doca < 0.05) ++iso.closetrk1;
    if (doca < 0.10) ++iso.closetrk2;
    if (ip.second.error() > 0.) {
      const double sig  = doca / ip.second.error();
      const double chi2 = sig * sig;
      if (chi2 > 0. && log(chi2) < 1.) ++iso.nTrkClose;
    }
  }

  iso.iso05   = safeDiv(bPt, bPt + sumPt05);
  iso.iso07   = safeDiv(bPt, bPt + sumPt07);
  iso.docatrk = (minDoca < 1e8) ? minDoca : kNoVal;
  return iso;
}

// ===========================================================================
//  dimuon candidates, and the channels built on top of them
// ===========================================================================
void BMMAnalyzer::buildDimuonCandidates(const edm::Event& iEvent,
                                        const std::vector<pat::Muon>& selectedMuons,
                                        const std::vector<const reco::Track*>& muonTracks,
                                        const std::vector<const pat::PackedCandidate*>& tracks,
                                        const reco::BeamSpot& bs,
                                        const std::vector<reco::Vertex>& vertices,
                                        const TransientTrackBuilder& ttBuilder,
                                        const edm::Handle<edm::View<reco::GenParticle> >& genParticles) {

  int nDimuon = 0;

  for (size_t i = 0; i < selectedMuons.size(); ++i) {
    const pat::Muon&   mu1  = selectedMuons[i];
    const reco::Track& trk1 = *muonTracks[i];
    for (size_t j = i + 1; j < selectedMuons.size(); ++j) {
      const pat::Muon&   mu2  = selectedMuons[j];
      const reco::Track& trk2 = *muonTracks[j];

      if (mu1.charge() * mu2.charge() >= 0) continue;

      TLorentzVector p1, p2;
      p1.SetPtEtaPhiM(mu1.pt(), mu1.eta(), mu1.phi(), nominalMuonMass);
      p2.SetPtEtaPhiM(mu2.pt(), mu2.eta(), mu2.phi(), nominalMuonMass);
      const TLorentzVector pmm = p1 + p2;

      if (pmm.M() < MuonMinDimuonMass_ || pmm.M() > MuonMaxDimuonMass_) continue;

      std::vector<reco::TransientTrack> muTT;
      muTT.push_back(ttBuilder.build(trk1));
      muTT.push_back(ttBuilder.build(trk2));

      KinematicConstrainedFit fit;
      if (!fit.BToMuMuFit(muTT, nominalMuonMass, nominalMuonMass)) continue;
      if (fit.getBhadronProb() < DimuonVtxProbCut_) continue;

      const GlobalPoint  sv = fit.getVertexPosition();
      const GlobalVector pB = fit.getBhadronMomentum();

      // ---- primary vertex association, three ways ----
      const int ipvSumPt2 = defaultPVIndex_;
      const int ipvZ      = bestPVbyClosestZ(vertices, sv.z());
      const int ipvAlpha  = bestPVbyPointingAngle(vertices, sv, pB);
      if (ipvSumPt2 < 0) continue;
      const reco::Vertex& pv      = vertices[ipvSumPt2];
      const reco::Vertex& pvZ     = (ipvZ >= 0)     ? vertices[ipvZ]     : pv;
      const reco::Vertex& pvAlpha = (ipvAlpha >= 0) ? vertices[ipvAlpha] : pv;

      // The B0 and Bs peaks sit within ~90 MeV of each other, so a single
      // mass hypothesis is used for the lifetime of both; the fit that
      // separates them runs downstream on mm_kin_mass.
      const bmm::VertexObservables o = computeVertexObservables(fit, pv, BdPDGMass_);
      if (!o.valid) continue;

      ++nDimuon;
      ++dimuon_counter_;
      const int mmIndex = (int)bmmRootTree_->mm_mass.size();

      bmmRootTree_->mm_mu1_index.push_back((int)i);
      bmmRootTree_->mm_mu2_index.push_back((int)j);
      bmmRootTree_->mm_mass.push_back(pmm.M());
      bmmRootTree_->mm_pt.push_back(pmm.Pt());
      bmmRootTree_->mm_eta.push_back(pmm.Eta());
      bmmRootTree_->mm_phi.push_back(pmm.Phi());

      bmmRootTree_->mm_kin_valid.push_back(1);
      bmmRootTree_->mm_kin_mass.push_back(fit.getBhadronMass());
      bmmRootTree_->mm_kin_masserr.push_back(fit.getBhadronMassErr());
      bmmRootTree_->mm_kin_pt.push_back(sqrt(pB.x() * pB.x() + pB.y() * pB.y()));
      bmmRootTree_->mm_kin_eta.push_back(pB.eta());
      bmmRootTree_->mm_kin_phi.push_back(pB.phi());
      bmmRootTree_->mm_kin_vtx_x.push_back(sv.x());
      bmmRootTree_->mm_kin_vtx_y.push_back(sv.y());
      bmmRootTree_->mm_kin_vtx_z.push_back(sv.z());
      bmmRootTree_->mm_kin_vtx_xErr.push_back(sqrt(fit.getVertex()->error().cxx()));
      bmmRootTree_->mm_kin_vtx_yErr.push_back(sqrt(fit.getVertex()->error().cyy()));
      bmmRootTree_->mm_kin_vtx_zErr.push_back(sqrt(fit.getVertex()->error().czz()));
      bmmRootTree_->mm_kin_vtx_chi2dof.push_back(safeDiv(fit.getVtxChi2(), fit.getVtxNdof()));
      bmmRootTree_->mm_kin_vtx_prob.push_back(fit.getBhadronProb());

      bmmRootTree_->mm_kin_lxy.push_back(o.lxy);
      bmmRootTree_->mm_kin_lxyErr.push_back(o.lxyErr);
      bmmRootTree_->mm_kin_slxy.push_back(o.slxy);
      bmmRootTree_->mm_kin_l3d.push_back(o.l3d);
      bmmRootTree_->mm_kin_l3dErr.push_back(o.l3dErr);
      bmmRootTree_->mm_kin_sl3d.push_back(o.sl3d);
      bmmRootTree_->mm_kin_alpha.push_back(o.alpha);
      bmmRootTree_->mm_kin_alphaErr.push_back(o.alphaErr);
      bmmRootTree_->mm_kin_cosAlpha.push_back(o.cosAlpha);
      bmmRootTree_->mm_kin_alpha2D.push_back(o.alpha2D);
      bmmRootTree_->mm_kin_cosAlpha2D.push_back(o.cosAlpha2D);
      bmmRootTree_->mm_kin_dRflight.push_back(o.dRflight);
      bmmRootTree_->mm_kin_chi2PVSVxy.push_back(o.chi2PVSVxy);

      // pointing angle with respect to the beam spot, the PV-independent
      // cross-check of the association above. The beam line is followed to
      // the z of the decay vertex through its slopes.
      {
        const double dxb = sv.x() - (BSx + (sv.z() - BSz) * BSdxdz);
        const double dyb = sv.y() - (BSy + (sv.z() - BSz) * BSdydz);
        const double lb  = sqrt(dxb * dxb + dyb * dyb);
        const double ptB = sqrt(pB.x() * pB.x() + pB.y() * pB.y());
        if (lb > 0. && ptB > 0.) {
          float cosb = float((dxb * pB.x() + dyb * pB.y()) / (lb * ptB));
          cosb = std::max(-1.f, std::min(1.f, cosb));
          bmmRootTree_->mm_kin_cosAlphaBS.push_back(cosb);
          bmmRootTree_->mm_kin_alphaBS.push_back(acos(cosb));
        } else {
          bmmRootTree_->mm_kin_cosAlphaBS.push_back(kNoVal);
          bmmRootTree_->mm_kin_alphaBS.push_back(kNoVal);
        }
      }

      bmmRootTree_->mm_kin_ct2D.push_back(o.ct2D);
      bmmRootTree_->mm_kin_ctErr2D.push_back(CalculateCtErrvertex(pv, fit, pB, BdPDGMass_));
      bmmRootTree_->mm_kin_ct3D.push_back(o.ct3D);
      // Leading term only in 3D; the rigorous 3D error is mm_kin_ctErrMPV.
      bmmRootTree_->mm_kin_ctErr3D.push_back(
          safeDiv(BdPDGMass_ * o.l3dErr * fabs(o.cosAlpha), pB.mag()));

      {
        // Beam-spot reference, taken at its nominal position so that the
        // value and the error from CalculateCtErrbeamspot use the same origin.
        const double dxb = sv.x() - BSx, dyb = sv.y() - BSy;
        const double ptB2 = pB.x() * pB.x() + pB.y() * pB.y();
        bmmRootTree_->mm_kin_ct2D_BS.push_back(BdPDGMass_ * (dxb * pB.x() + dyb * pB.y()) / ptB2);
        bmmRootTree_->mm_kin_ctErr2D_BS.push_back(CalculateCtErrbeamspot(bs, fit, pB, BdPDGMass_));
      }
      {
        const bmm::VertexObservables oz = computeVertexObservables(fit, pvZ, BdPDGMass_);
        bmmRootTree_->mm_kin_ct2D_closestZ.push_back(oz.valid ? oz.ct2D : kNoVal);
        bmmRootTree_->mm_kin_ctErr2D_closestZ.push_back(CalculateCtErrvertex(pvZ, fit, pB, BdPDGMass_));
      }
      {
        const bmm::VertexObservables oa = computeVertexObservables(fit, pvAlpha, BdPDGMass_);
        bmmRootTree_->mm_kin_ct2D_alpha.push_back(oa.valid ? oa.ct2D : kNoVal);
        bmmRootTree_->mm_kin_ctErr2D_alpha.push_back(CalculateCtErrvertex(pvAlpha, fit, pB, BdPDGMass_));
      }
      {
        double ctMPV = kNoVal, ctErrMPV = kNoVal;
        CalculateCtMPV(pv, fit, BdPDGMass_, ctMPV, ctErrMPV);
        bmmRootTree_->mm_kin_ctMPV.push_back(ctMPV);
        bmmRootTree_->mm_kin_ctErrMPV.push_back(ctErrMPV);
      }

      bmmRootTree_->mm_kin_tau.push_back(o.ct3D / kCcmPerPs);
      bmmRootTree_->mm_kin_tauErr.push_back(
          safeDiv(BdPDGMass_ * o.l3dErr * fabs(o.cosAlpha) / pB.mag(), kCcmPerPs));

      bmmRootTree_->mm_kin_pvip.push_back(o.pvip);
      bmmRootTree_->mm_kin_pvipErr.push_back(o.pvipErr);
      bmmRootTree_->mm_kin_spvip.push_back(o.spvip);
      bmmRootTree_->mm_kin_pv_index.push_back(ipvSumPt2);
      bmmRootTree_->mm_kin_pvz_index.push_back(ipvZ);
      bmmRootTree_->mm_kin_pvalpha_index.push_back(ipvAlpha);
      bmmRootTree_->mm_kin_pv_ntrk.push_back(pv.nTracks());

      bmmRootTree_->mm_doca.push_back(twoTrackDOCA(muTT[0], muTT[1]));

      // ---- transverse bending topology: cowboy vs seagull ----
      {
        const bmm::DimuonTopologyInfo topo = classifyDimuonTopology(mu1, mu2, bFieldZ_);
        bmmRootTree_->mm_dphi.push_back(reco::deltaPhi(mu1.phi(), mu2.phi()));
        bmmRootTree_->mm_deta.push_back(topo.deta);
        bmmRootTree_->mm_dr.push_back(topo.dr);
        bmmRootTree_->mm_topology.push_back(topo.category);
        bmmRootTree_->mm_cowboy.push_back(topo.category == bmm::kCowboy   ?  1 :
                                          topo.category == bmm::kSeagull  ? -1 : 0);
        bmmRootTree_->mm_dphiSigned.push_back(topo.dphiSigned);
        bmmRootTree_->mm_openingAngle.push_back(topo.openingAngle);
        bmmRootTree_->mm_ptAsym.push_back(topo.ptAsym);
        bmmRootTree_->mm_cosThetaStar.push_back(topo.cosThetaStar);
      }

      // ---- isolation and additional tracks ----
      std::vector<const reco::Track*> candTracks;
      candTracks.push_back(&trk1);
      candTracks.push_back(&trk2);
      const bmm::IsolationObservables iso = computeIsolation(fit, tracks, candTracks, pv, ttBuilder);
      bmmRootTree_->mm_iso05.push_back(iso.iso05);
      bmmRootTree_->mm_iso07.push_back(iso.iso07);
      bmmRootTree_->mm_docatrk.push_back(iso.docatrk);
      bmmRootTree_->mm_closetrk.push_back(iso.closetrk);
      bmmRootTree_->mm_closetrk1.push_back(iso.closetrk1);
      bmmRootTree_->mm_closetrk2.push_back(iso.closetrk2);
      bmmRootTree_->mm_nTrkClose.push_back(iso.nTrkClose);

      // per-muon isolation, same construction with the muon as the axis
      {
        double sum1 = 0., sum2 = 0.;
        for (const pat::PackedCandidate* cand : tracks) {
          const reco::Track& trk = cand->pseudoTrack();
          if (cand->pt() < 0.5) continue;
          if (fabs(trk.dz(pv.position())) > 0.5) continue;
          bool isCandTrack = false;
          for (const reco::Track* v : candTracks)
            if (v && fabs(v->pt() - trk.pt()) < 1e-4 &&
                reco::deltaR(v->eta(), v->phi(), trk.eta(), trk.phi()) < 1e-4) { isCandTrack = true; break; }
          if (isCandTrack) continue;
          if (reco::deltaR(mu1.eta(), mu1.phi(), trk.eta(), trk.phi()) < 0.5) sum1 += cand->pt();
          if (reco::deltaR(mu2.eta(), mu2.phi(), trk.eta(), trk.phi()) < 0.5) sum2 += cand->pt();
        }
        bmmRootTree_->mm_m1iso.push_back(safeDiv(mu1.pt(), mu1.pt() + sum1));
        bmmRootTree_->mm_m2iso.push_back(safeDiv(mu2.pt(), mu2.pt() + sum2));
      }

      {
        const double p1v = maxOtherVertexProb(muTT[0], tracks, candTracks, ttBuilder);
        const double p2v = maxOtherVertexProb(muTT[1], tracks, candTracks, ttBuilder);
        bmmRootTree_->mm_otherVtxMaxProb1.push_back(p1v);
        bmmRootTree_->mm_otherVtxMaxProb2.push_back(p2v);
        bmmRootTree_->mm_otherVtxMaxProb.push_back(std::max(p1v, p2v));
      }

      // ---- ATLAS |d0| significances and the smaller longitudinal
      //      projection of the muon momenta on the B direction ----
      {
        const double d0_1 = fabs(trk1.dxy(pv.position()));
        const double d0_2 = fabs(trk2.dxy(pv.position()));
        const double s1 = safeDiv(d0_1, trk1.dxyError());
        const double s2 = safeDiv(d0_2, trk2.dxyError());
        bmmRootTree_->mm_d0maxSig.push_back(std::max(s1, s2));
        bmmRootTree_->mm_d0minSig.push_back(std::min(s1, s2));

        const double ptB = sqrt(pB.x() * pB.x() + pB.y() * pB.y());
        const double pl1 = (p1.Px() * pB.x() + p1.Py() * pB.y()) / ptB;
        const double pl2 = (p2.Px() * pB.x() + p2.Py() * pB.y()) / ptB;
        bmmRootTree_->mm_plmin.push_back(std::min(pl1, pl2));
      }

      // ---- alternative mass hypotheses ----
      // The same two tracks reconstructed as K pi, K K, pi pi or p K: this is
      // where the two-body hadronic decays land once both hadrons are taken
      // for muons, and it is the handle on the peaking background that is
      // specific to the B0.
      {
        auto massUnder = [&](double m1, double m2) {
          TLorentzVector a, b;
          a.SetPtEtaPhiM(mu1.pt(), mu1.eta(), mu1.phi(), m1);
          b.SetPtEtaPhiM(mu2.pt(), mu2.eta(), mu2.phi(), m2);
          return (a + b).M();
        };
        bmmRootTree_->mm_mass_kpi.push_back(massUnder(nominalKaonMass, nominalPionMass));
        bmmRootTree_->mm_mass_pik.push_back(massUnder(nominalPionMass, nominalKaonMass));
        bmmRootTree_->mm_mass_kk.push_back(massUnder(nominalKaonMass, nominalKaonMass));
        bmmRootTree_->mm_mass_pipi.push_back(massUnder(nominalPionMass, nominalPionMass));
        bmmRootTree_->mm_mass_pk.push_back(massUnder(nominalProtonMass, nominalKaonMass));
        bmmRootTree_->mm_mass_kp.push_back(massUnder(nominalKaonMass, nominalProtonMass));
      }

      // ---- generator match ----
      int genPdgId = 0, genCat = bmm::kUnknown, genMatch = 0;
      float genMass = kNoVal, genPt = kNoVal, genEta = kNoVal;
      float genLxy = kNoVal, genL3d = kNoVal, genTau = kNoVal;
      if (isMCstudy_ && genParticles.isValid()) {
        const reco::Candidate* g1 = genMatchTrack(mu1, genParticles);
        const reco::Candidate* g2 = genMatchTrack(mu2, genParticles);
        if (g1 && g2 && abs(g1->pdgId()) == 13 && abs(g2->pdgId()) == 13 &&
            g1->numberOfMothers() && g2->numberOfMothers()) {
          const reco::Candidate* m1 = g1->mother(0);
          const reco::Candidate* m2 = g2->mother(0);
          if (m1 == m2 && m1 && isBHadron(abs(m1->pdgId()))) {
            genMatch = 1;
            genPdgId = m1->pdgId();
            genMass  = m1->mass();
            genPt    = m1->pt();
            genEta   = m1->eta();
            genCat   = classifyGenDecay(*m1);
            // The muon production point is the B decay vertex. The B
            // production point is the vertex of the head of its chain, not of
            // m1 itself: for an oscillated B0 the two differ by the whole
            // mixing path, and only the head gives the total proper time.
            const reco::Candidate* head = m1;
            for (int depth = 0; depth < 20; ++depth) {
              const reco::Candidate* mom = head->numberOfMothers() ? head->mother(0) : nullptr;
              if (!mom || !isBHadron(mom->pdgId())) break;
              head = mom;
            }
            const double sx = g1->vx() - head->vx();
            const double sy = g1->vy() - head->vy();
            const double sz = g1->vz() - head->vz();
            genLxy = sqrt(sx * sx + sy * sy);
            genL3d = sqrt(sx * sx + sy * sy + sz * sz);
            if (m1->p() > 0.) genTau = genL3d * m1->mass() / m1->p() / kCcmPerPs;
          }
        }
      }
      bmmRootTree_->mm_gen_pdgId.push_back(genPdgId);
      bmmRootTree_->mm_gen_cat.push_back(genCat);
      bmmRootTree_->mm_gen_match.push_back(genMatch);
      bmmRootTree_->mm_gen_mass.push_back(genMass);
      bmmRootTree_->mm_gen_pt.push_back(genPt);
      bmmRootTree_->mm_gen_eta.push_back(genEta);
      bmmRootTree_->mm_gen_lxy.push_back(genLxy);
      bmmRootTree_->mm_gen_l3d.push_back(genL3d);
      bmmRootTree_->mm_gen_tau.push_back(genTau);

      // ---- channels built on this dimuon ----
      // The J/psi window is applied both before the fit, on the raw pair mass,
      // and after it, on the unconstrained fitted mass, before the dimuon is
      // reused as the J/psi of the normalization and control channels.
      const bool inJpsiWindow = fabs(pmm.M() - nominalJpsiMass) < JpsiMassWindowBeforeFit_ &&
                                fabs(fit.getBhadronMass() - nominalJpsiMass) < JpsiMassWindowAfterFit_ &&
                                pmm.Pt() > JpsiPtCut_;
      if (inJpsiWindow && doNormalizationChannel_)
        buildBToJpsiKCandidates(mmIndex, mu1, trk1, mu2, trk2, tracks, selectedMuons,
                                bs, vertices, ttBuilder);
      if (inJpsiWindow && doControlChannel_)
        buildBToJpsiPhiCandidates(mmIndex, mu1, trk1, mu2, trk2, tracks,
                                  bs, vertices, ttBuilder);
    }
  }

  bmmRootTree_->ndimuons = nDimuon;
  (void)iEvent;
}

// ===========================================================================
//  B+ -> J/psi(mu mu) K+   -- normalization channel
// ===========================================================================
void BMMAnalyzer::buildBToJpsiKCandidates(int mmIndex,
                                          const pat::Muon& mu1, const reco::Track& trk1,
                                          const pat::Muon& mu2, const reco::Track& trk2,
                                          const std::vector<const pat::PackedCandidate*>& tracks,
                                          const std::vector<pat::Muon>& selectedMuons,
                                          const reco::BeamSpot& bs,
                                          const std::vector<reco::Vertex>& vertices,
                                          const TransientTrackBuilder& ttBuilder) {

  if (defaultPVIndex_ < 0) return;
  const reco::Vertex& pv = vertices[defaultPVIndex_];

  TLorentzVector p1, p2;
  p1.SetPtEtaPhiM(mu1.pt(), mu1.eta(), mu1.phi(), nominalMuonMass);
  p2.SetPtEtaPhiM(mu2.pt(), mu2.eta(), mu2.phi(), nominalMuonMass);

  for (const pat::PackedCandidate* cand : tracks) {
    if (cand->pt() < KaonTrackPtCut_) continue;
    const reco::Track& ktrk = cand->pseudoTrack();

    // veto the tracks that are already the muons of this dimuon
    if (reco::deltaR(mu1.eta(), mu1.phi(), ktrk.eta(), ktrk.phi()) < 1e-3) continue;
    if (reco::deltaR(mu2.eta(), mu2.phi(), ktrk.eta(), ktrk.phi()) < 1e-3) continue;

    TLorentzVector pk;
    pk.SetPtEtaPhiM(cand->pt(), cand->eta(), cand->phi(), nominalKaonMass);
    const double mBu = (p1 + p2 + pk).M();
    if (mBu < BuLowerMassCutBeforeFit_ || mBu > BuUpperMassCutBeforeFit_) continue;

    std::vector<reco::TransientTrack> tt;
    tt.push_back(ttBuilder.build(trk1));
    tt.push_back(ttBuilder.build(trk2));
    tt.push_back(ttBuilder.build(ktrk));

    KinematicConstrainedFit fit;
    if (!fit.BToJpsiKFit(tt, nominalMuonMass, nominalKaonMass, nominalJpsiMass)) continue;
    if (fit.getBhadronProb() < DimuonVtxProbCut_) continue;

    // Unconstrained three-track fit, for the mass cross-check. Run only for
    // candidates that survived the constrained fit, so the extra fit costs
    // nothing on the combinatorics that get thrown away anyway.
    KinematicConstrainedFit nofit;
    const bool nofitOk = nofit.fitVertex(tt, {nominalMuonMass, nominalMuonMass, nominalKaonMass});

    const bmm::VertexObservables o = computeVertexObservables(fit, pv, BuPDGMass_);
    if (!o.valid) continue;

    ++bkmm_counter_;
    const GlobalVector pB = fit.getBhadronMomentum();
    const GlobalPoint  sv = fit.getVertexPosition();

    bmmRootTree_->bkmm_mm_index.push_back(mmIndex);
    bmmRootTree_->bkmm_kaon_pt.push_back(cand->pt());
    bmmRootTree_->bkmm_kaon_eta.push_back(cand->eta());
    bmmRootTree_->bkmm_kaon_phi.push_back(cand->phi());
    bmmRootTree_->bkmm_kaon_charge.push_back(cand->charge());
    bmmRootTree_->bkmm_kaon_dxySig.push_back(safeDiv(fabs(ktrk.dxy(pv.position())), ktrk.dxyError()));
    bmmRootTree_->bkmm_kaon_dzSig.push_back(safeDiv(fabs(ktrk.dz(pv.position())), ktrk.dzError()));
    bmmRootTree_->bkmm_kaon_normChi2.push_back(ktrk.normalizedChi2());
    bmmRootTree_->bkmm_kaon_nPixHit.push_back(ktrk.hitPattern().numberOfValidPixelHits());
    bmmRootTree_->bkmm_kaon_nTrkLayer.push_back(ktrk.hitPattern().trackerLayersWithMeasurement());
    bmmRootTree_->bkmm_kaon_isMuon.push_back(matchTrackToMuon(*cand, selectedMuons) >= 0 ? 1 : 0);

    bmmRootTree_->bkmm_jpsimc_valid.push_back(1);
    bmmRootTree_->bkmm_jpsimc_mass.push_back(fit.getBhadronMass());
    bmmRootTree_->bkmm_jpsimc_masserr.push_back(fit.getBhadronMassErr());
    bmmRootTree_->bkmm_jpsimc_pt.push_back(sqrt(pB.x() * pB.x() + pB.y() * pB.y()));
    bmmRootTree_->bkmm_jpsimc_eta.push_back(pB.eta());
    bmmRootTree_->bkmm_jpsimc_phi.push_back(pB.phi());
    bmmRootTree_->bkmm_jpsimc_vtx_x.push_back(sv.x());
    bmmRootTree_->bkmm_jpsimc_vtx_y.push_back(sv.y());
    bmmRootTree_->bkmm_jpsimc_vtx_z.push_back(sv.z());
    bmmRootTree_->bkmm_jpsimc_vtx_chi2dof.push_back(safeDiv(fit.getVtxChi2(), fit.getVtxNdof()));
    bmmRootTree_->bkmm_jpsimc_vtx_prob.push_back(fit.getBhadronProb());
    bmmRootTree_->bkmm_jpsimc_lxy.push_back(o.lxy);
    bmmRootTree_->bkmm_jpsimc_slxy.push_back(o.slxy);
    bmmRootTree_->bkmm_jpsimc_l3d.push_back(o.l3d);
    bmmRootTree_->bkmm_jpsimc_sl3d.push_back(o.sl3d);
    bmmRootTree_->bkmm_jpsimc_alpha.push_back(o.alpha);
    bmmRootTree_->bkmm_jpsimc_cosAlpha.push_back(o.cosAlpha);
    bmmRootTree_->bkmm_jpsimc_ct2D.push_back(o.ct2D);
    bmmRootTree_->bkmm_jpsimc_ctErr2D.push_back(CalculateCtErrvertex(pv, fit, pB, BuPDGMass_));
    bmmRootTree_->bkmm_jpsimc_ct3D.push_back(o.ct3D);
    bmmRootTree_->bkmm_jpsimc_pvip.push_back(o.pvip);
    bmmRootTree_->bkmm_jpsimc_spvip.push_back(o.spvip);
    bmmRootTree_->bkmm_nofit_mass.push_back(nofitOk ? nofit.getBhadronMass() : kNoVal);

    std::vector<const reco::Track*> candTracks;
    candTracks.push_back(&trk1);
    candTracks.push_back(&trk2);
    candTracks.push_back(&ktrk);
    const bmm::IsolationObservables iso = computeIsolation(fit, tracks, candTracks, pv, ttBuilder);
    bmmRootTree_->bkmm_iso05.push_back(iso.iso05);
    bmmRootTree_->bkmm_docatrk.push_back(iso.docatrk);
    bmmRootTree_->bkmm_closetrk.push_back(iso.closetrk);

    bmmRootTree_->bkmm_gen_pdgId.push_back(0);
    bmmRootTree_->bkmm_gen_match.push_back(0);
  }
  (void)bs;
}

// ===========================================================================
//  Bs -> J/psi(mu mu) phi(K K)   -- lifetime control channel
// ===========================================================================
void BMMAnalyzer::buildBToJpsiPhiCandidates(int mmIndex,
                                            const pat::Muon& mu1, const reco::Track& trk1,
                                            const pat::Muon& mu2, const reco::Track& trk2,
                                            const std::vector<const pat::PackedCandidate*>& tracks,
                                            const reco::BeamSpot& bs,
                                            const std::vector<reco::Vertex>& vertices,
                                            const TransientTrackBuilder& ttBuilder) {

  if (defaultPVIndex_ < 0) return;
  const reco::Vertex& pv = vertices[defaultPVIndex_];

  TLorentzVector p1, p2;
  p1.SetPtEtaPhiM(mu1.pt(), mu1.eta(), mu1.phi(), nominalMuonMass);
  p2.SetPtEtaPhiM(mu2.pt(), mu2.eta(), mu2.phi(), nominalMuonMass);
  const TLorentzVector pJpsi = p1 + p2;

  for (size_t a = 0; a < tracks.size(); ++a) {
    const pat::PackedCandidate* c1 = tracks[a];
    if (c1->pt() < KaonTrackPtCut_) continue;
    const reco::Track& k1trk = c1->pseudoTrack();
    if (reco::deltaR(mu1.eta(), mu1.phi(), k1trk.eta(), k1trk.phi()) < 1e-3) continue;
    if (reco::deltaR(mu2.eta(), mu2.phi(), k1trk.eta(), k1trk.phi()) < 1e-3) continue;

    for (size_t b = a + 1; b < tracks.size(); ++b) {
      const pat::PackedCandidate* c2 = tracks[b];
      if (c2->pt() < KaonTrackPtCut_) continue;
      if (c1->charge() * c2->charge() >= 0) continue;
      if (fabs(c1->dz(pv.position()) - c2->dz(pv.position())) > 1.0) continue;
      const reco::Track& k2trk = c2->pseudoTrack();
      if (reco::deltaR(mu1.eta(), mu1.phi(), k2trk.eta(), k2trk.phi()) < 1e-3) continue;
      if (reco::deltaR(mu2.eta(), mu2.phi(), k2trk.eta(), k2trk.phi()) < 1e-3) continue;

      TLorentzVector pk1, pk2;
      pk1.SetPtEtaPhiM(c1->pt(), c1->eta(), c1->phi(), nominalKaonMass);
      pk2.SetPtEtaPhiM(c2->pt(), c2->eta(), c2->phi(), nominalKaonMass);
      const double mKK = (pk1 + pk2).M();
      if (fabs(mKK - nominalPhiMass) > PhiMassWindowBeforeFit_) continue;

      const double mBs = (pJpsi + pk1 + pk2).M();
      if (mBs < BsLowerMassCutBeforeFit_ || mBs > BsUpperMassCutBeforeFit_) continue;

      std::vector<reco::TransientTrack> tt;
      tt.push_back(ttBuilder.build(trk1));
      tt.push_back(ttBuilder.build(trk2));
      tt.push_back(ttBuilder.build(k1trk));
      tt.push_back(ttBuilder.build(k2trk));

      KinematicConstrainedFit fit;
      if (!fit.BToJpsiPhiFit(tt, nominalMuonMass, nominalKaonMass, nominalJpsiMass)) continue;
      if (fit.getBhadronProb() < DimuonVtxProbCut_) continue;

      const bmm::VertexObservables o = computeVertexObservables(fit, pv, BsPDGMass_);
      if (!o.valid) continue;

      // ---- transversity angles from the refitted daughters, following the
      //      construction in BsToJpsiPhiAnalysis. Computed before anything is
      //      written, because the fitted K K mass is also the after-fit phi
      //      selection. The phi itself is deliberately left unconstrained in
      //      the fit: only the J/psi carries a mass constraint. ----
      const std::vector<RefCountedKinematicParticle>& dau = fit.getDaughters();
      float costheta = kNoVal, cospsi = kNoVal, phiangle = kNoVal, mKKfit = kNoVal;
      if (dau.size() == 4) {
        auto toLV = [](const RefCountedKinematicParticle& p, double m) {
          const GlobalVector v = p->currentState().globalMomentum();
          TLorentzVector lv;
          lv.SetXYZM(v.x(), v.y(), v.z(), m);
          return lv;
        };
        const TLorentzVector lmu1 = toLV(dau[0], nominalMuonMass);
        const TLorentzVector lmu2 = toLV(dau[1], nominalMuonMass);
        const TLorentzVector lk1  = toLV(dau[2], nominalKaonMass);
        const TLorentzVector lk2  = toLV(dau[3], nominalKaonMass);

        const TLorentzVector lMuPlus = (mu1.charge() > 0) ? lmu1 : lmu2;
        const TLorentzVector lKPlus  = (c1->charge() > 0) ? lk1 : lk2;
        const TLorentzVector pjpsi = lmu1 + lmu2;
        const TLorentzVector pphi  = lk1 + lk2;
        mKKfit = pphi.M();

        // boost into the J/psi rest frame
        TVector3 p3_JPsi = pjpsi.Vect();
        p3_JPsi *= -1. / pjpsi.E();
        TLorentzRotation boost_jpsi(p3_JPsi);
        const TVector3 p3_JPsi_muplus = boost_jpsi.VectorMultiplication(lMuPlus).Vect();
        const TVector3 p3_JPsi_Kplus  = boost_jpsi.VectorMultiplication(lKPlus).Vect();
        const TVector3 p3_JPsi_phi    = boost_jpsi.VectorMultiplication(pphi).Vect();

        TVector3 x = p3_JPsi_phi.Unit();
        TVector3 y = p3_JPsi_Kplus.Unit() - (x * (x * p3_JPsi_Kplus.Unit()));
        y = y.Unit();
        const TVector3 z = x.Cross(y);

        costheta = p3_JPsi_muplus.Unit() * z;
        if (fabs(costheta) < 1.) {
          const double cos_phi = p3_JPsi_muplus.Unit() * x / sqrt(1. - costheta * costheta);
          const double sin_phi = p3_JPsi_muplus.Unit() * y / sqrt(1. - costheta * costheta);
          phiangle = acos(std::max(-1., std::min(1., cos_phi)));
          if (sin_phi < 0.) phiangle = -phiangle;
        }

        // boost into the phi rest frame
        TVector3 p3_phi = pphi.Vect();
        p3_phi *= -1. / pphi.E();
        TLorentzRotation boost_phi(p3_phi);
        const TVector3 p3_phi_Kplus = boost_phi.VectorMultiplication(lKPlus).Vect();
        const TVector3 p3_phi_JPsi  = boost_phi.VectorMultiplication(pjpsi).Vect();
        cospsi = -1. * (p3_phi_Kplus.Unit() * p3_phi_JPsi.Unit());
      }
      if (mKKfit != kNoVal && fabs(mKKfit - nominalPhiMass) > PhiMassWindowAfterFit_) continue;

      ++bkkmm_counter_;
      const GlobalVector pB = fit.getBhadronMomentum();

      bmmRootTree_->bkkmm_mm_index.push_back(mmIndex);
      bmmRootTree_->bkkmm_kaon1_pt.push_back(c1->pt());
      bmmRootTree_->bkkmm_kaon1_eta.push_back(c1->eta());
      bmmRootTree_->bkkmm_kaon1_phi.push_back(c1->phi());
      bmmRootTree_->bkkmm_kaon1_charge.push_back(c1->charge());
      bmmRootTree_->bkkmm_kaon2_pt.push_back(c2->pt());
      bmmRootTree_->bkkmm_kaon2_eta.push_back(c2->eta());
      bmmRootTree_->bkkmm_kaon2_phi.push_back(c2->phi());
      bmmRootTree_->bkkmm_kaon2_charge.push_back(c2->charge());
      bmmRootTree_->bkkmm_phi_mass.push_back(mKK);

      bmmRootTree_->bkkmm_jpsimc_valid.push_back(1);
      bmmRootTree_->bkkmm_jpsimc_mass.push_back(fit.getBhadronMass());
      bmmRootTree_->bkkmm_jpsimc_masserr.push_back(fit.getBhadronMassErr());
      bmmRootTree_->bkkmm_jpsimc_pt.push_back(sqrt(pB.x() * pB.x() + pB.y() * pB.y()));
      bmmRootTree_->bkkmm_jpsimc_eta.push_back(pB.eta());
      bmmRootTree_->bkkmm_jpsimc_phi.push_back(pB.phi());
      bmmRootTree_->bkkmm_jpsimc_vtx_chi2dof.push_back(safeDiv(fit.getVtxChi2(), fit.getVtxNdof()));
      bmmRootTree_->bkkmm_jpsimc_vtx_prob.push_back(fit.getBhadronProb());
      bmmRootTree_->bkkmm_jpsimc_lxy.push_back(o.lxy);
      bmmRootTree_->bkkmm_jpsimc_slxy.push_back(o.slxy);
      bmmRootTree_->bkkmm_jpsimc_l3d.push_back(o.l3d);
      bmmRootTree_->bkkmm_jpsimc_sl3d.push_back(o.sl3d);
      bmmRootTree_->bkkmm_jpsimc_alpha.push_back(o.alpha);
      bmmRootTree_->bkkmm_jpsimc_cosAlpha.push_back(o.cosAlpha);
      bmmRootTree_->bkkmm_jpsimc_ct2D.push_back(o.ct2D);
      bmmRootTree_->bkkmm_jpsimc_ctErr2D.push_back(CalculateCtErrvertex(pv, fit, pB, BsPDGMass_));
      bmmRootTree_->bkkmm_jpsimc_ct3D.push_back(o.ct3D);
      bmmRootTree_->bkkmm_jpsimc_pvip.push_back(o.pvip);
      bmmRootTree_->bkkmm_jpsimc_spvip.push_back(o.spvip);

      bmmRootTree_->bkkmm_phi_mass_fit.push_back(mKKfit);
      bmmRootTree_->bkkmm_costheta.push_back(costheta);
      bmmRootTree_->bkkmm_cospsi.push_back(cospsi);
      bmmRootTree_->bkkmm_phiangle.push_back(phiangle);
      bmmRootTree_->bkkmm_gen_match.push_back(0);
    }
  }
  (void)bs;
}

// ===========================================================================
//  two-body hadronic candidates -- the peaking background
//
//  Every opposite-sign track pair in the B mass region is reconstructed under
//  each relevant mass hypothesis, including mu mu. The mu mu mass is what the
//  pair looks like once both hadrons are misidentified, i.e. exactly where it
//  contaminates the B0 window; the hypothesis masses identify what the pair
//  actually is. Storing the muon-identification variables of the tracks that
//  do have a matched muon gives the per-track misidentification handle.
// ===========================================================================
void BMMAnalyzer::buildHadronicCandidates(const std::vector<const pat::PackedCandidate*>& tracks,
                                          const std::vector<pat::Muon>& selectedMuons,
                                          const std::vector<float>& softMva,
                                          const reco::BeamSpot& bs,
                                          const std::vector<reco::Vertex>& vertices,
                                          const TransientTrackBuilder& ttBuilder,
                                          const edm::Handle<edm::View<reco::GenParticle> >& genParticles) {

  if (defaultPVIndex_ < 0) return;
  const reco::Vertex& pv = vertices[defaultPVIndex_];

  // Widest window that contains B0 -> K pi, Bs -> K K, B0 -> pi pi and
  // Lb -> p K / p pi under any of the hypotheses considered.
  const double mLow  = std::min(BdLowerMassCutBeforeFit_, BsLowerMassCutBeforeFit_) - 0.5;
  const double mHigh = std::max(BdUpperMassCutBeforeFit_, BsUpperMassCutBeforeFit_) + 0.5;

  for (size_t a = 0; a < tracks.size(); ++a) {
    const pat::PackedCandidate* c1 = tracks[a];
    if (c1->pt() < HadronTrackPtCut_) continue;

    for (size_t b = a + 1; b < tracks.size(); ++b) {
      const pat::PackedCandidate* c2 = tracks[b];
      if (c2->pt() < HadronTrackPtCut_) continue;
      if (c1->charge() * c2->charge() >= 0) continue;
      // Cheap longitudinal compatibility first: this loop is quadratic in the
      // track multiplicity, and a vertex fit per surviving pair is by far the
      // most expensive thing the module does.
      if (fabs(c1->dz(pv.position()) - c2->dz(pv.position())) > 1.0) continue;

      auto massUnder = [&](double m1, double m2) {
        TLorentzVector x, y;
        x.SetPtEtaPhiM(c1->pt(), c1->eta(), c1->phi(), m1);
        y.SetPtEtaPhiM(c2->pt(), c2->eta(), c2->phi(), m2);
        return (x + y).M();
      };

      // Preselect on the pion-pion hypothesis, the lightest of the set, so
      // that no heavier hypothesis in the window is lost.
      const double mPiPi = massUnder(nominalPionMass, nominalPionMass);
      const double mPP   = massUnder(nominalProtonMass, nominalProtonMass);
      if (mPP < mLow || mPiPi > mHigh) continue;

      TLorentzVector x1, x2;
      x1.SetPtEtaPhiM(c1->pt(), c1->eta(), c1->phi(), nominalPionMass);
      x2.SetPtEtaPhiM(c2->pt(), c2->eta(), c2->phi(), nominalPionMass);
      if ((x1 + x2).Pt() < HadronPairPtCut_) continue;

      const reco::Track& t1 = c1->pseudoTrack();
      const reco::Track& t2 = c2->pseudoTrack();

      std::vector<reco::TransientTrack> tt;
      tt.push_back(ttBuilder.build(t1));
      tt.push_back(ttBuilder.build(t2));

      // The vertex position does not depend on the mass hypothesis at the
      // level of precision that matters here, so a single fit under the
      // pion-pion hypothesis serves all of them.
      KinematicConstrainedFit fit;
      if (!fit.TwoBodyHadronicFit(tt, nominalPionMass, nominalPionMass)) continue;
      if (fit.getBhadronProb() < DimuonVtxProbCut_) continue;

      const bmm::VertexObservables o = computeVertexObservables(fit, pv, BdPDGMass_);
      if (!o.valid) continue;

      ++hh_counter_;
      const GlobalVector pB = fit.getBhadronMomentum();
      const GlobalPoint  sv = fit.getVertexPosition();

      bmmRootTree_->hh_trk1_pt.push_back(c1->pt());
      bmmRootTree_->hh_trk1_eta.push_back(c1->eta());
      bmmRootTree_->hh_trk1_phi.push_back(c1->phi());
      bmmRootTree_->hh_trk1_charge.push_back(c1->charge());
      bmmRootTree_->hh_trk2_pt.push_back(c2->pt());
      bmmRootTree_->hh_trk2_eta.push_back(c2->eta());
      bmmRootTree_->hh_trk2_phi.push_back(c2->phi());
      bmmRootTree_->hh_trk2_charge.push_back(c2->charge());

      bmmRootTree_->hh_trk1_dxySig.push_back(safeDiv(fabs(t1.dxy(pv.position())), t1.dxyError()));
      bmmRootTree_->hh_trk1_dzSig.push_back(safeDiv(fabs(t1.dz(pv.position())), t1.dzError()));
      bmmRootTree_->hh_trk1_normChi2.push_back(t1.normalizedChi2());
      bmmRootTree_->hh_trk1_nPixHit.push_back(t1.hitPattern().numberOfValidPixelHits());
      bmmRootTree_->hh_trk1_nTrkLayer.push_back(t1.hitPattern().trackerLayersWithMeasurement());
      bmmRootTree_->hh_trk1_highPurity.push_back(t1.quality(reco::Track::highPurity));
      bmmRootTree_->hh_trk2_dxySig.push_back(safeDiv(fabs(t2.dxy(pv.position())), t2.dxyError()));
      bmmRootTree_->hh_trk2_dzSig.push_back(safeDiv(fabs(t2.dz(pv.position())), t2.dzError()));
      bmmRootTree_->hh_trk2_normChi2.push_back(t2.normalizedChi2());
      bmmRootTree_->hh_trk2_nPixHit.push_back(t2.hitPattern().numberOfValidPixelHits());
      bmmRootTree_->hh_trk2_nTrkLayer.push_back(t2.hitPattern().trackerLayersWithMeasurement());
      bmmRootTree_->hh_trk2_highPurity.push_back(t2.quality(reco::Track::highPurity));

      const int mu1Index = matchTrackToMuon(*c1, selectedMuons);
      const int mu2Index = matchTrackToMuon(*c2, selectedMuons);
      bmmRootTree_->hh_trk1_muIndex.push_back(mu1Index);
      bmmRootTree_->hh_trk2_muIndex.push_back(mu2Index);
      bmmRootTree_->hh_trk1_muSoftMva.push_back(
          (mu1Index >= 0 && mu1Index < (int)softMva.size()) ? softMva[mu1Index] : kNoVal);
      bmmRootTree_->hh_trk2_muSoftMva.push_back(
          (mu2Index >= 0 && mu2Index < (int)softMva.size()) ? softMva[mu2Index] : kNoVal);

      bmmRootTree_->hh_valid.push_back(1);
      bmmRootTree_->hh_pt.push_back(sqrt(pB.x() * pB.x() + pB.y() * pB.y()));
      bmmRootTree_->hh_eta.push_back(pB.eta());
      bmmRootTree_->hh_phi.push_back(pB.phi());
      bmmRootTree_->hh_vtx_x.push_back(sv.x());
      bmmRootTree_->hh_vtx_y.push_back(sv.y());
      bmmRootTree_->hh_vtx_z.push_back(sv.z());
      bmmRootTree_->hh_vtx_chi2dof.push_back(safeDiv(fit.getVtxChi2(), fit.getVtxNdof()));
      bmmRootTree_->hh_vtx_prob.push_back(fit.getBhadronProb());
      bmmRootTree_->hh_lxy.push_back(o.lxy);
      bmmRootTree_->hh_slxy.push_back(o.slxy);
      bmmRootTree_->hh_l3d.push_back(o.l3d);
      bmmRootTree_->hh_sl3d.push_back(o.sl3d);
      bmmRootTree_->hh_alpha.push_back(o.alpha);
      bmmRootTree_->hh_cosAlpha.push_back(o.cosAlpha);
      bmmRootTree_->hh_ct2D.push_back(o.ct2D);
      bmmRootTree_->hh_ctErr2D.push_back(CalculateCtErrvertex(pv, fit, pB, BdPDGMass_));
      bmmRootTree_->hh_doca.push_back(twoTrackDOCA(tt[0], tt[1]));

      bmmRootTree_->hh_mass_mumu.push_back(massUnder(nominalMuonMass, nominalMuonMass));
      bmmRootTree_->hh_mass_kpi.push_back(massUnder(nominalKaonMass, nominalPionMass));
      bmmRootTree_->hh_mass_pik.push_back(massUnder(nominalPionMass, nominalKaonMass));
      bmmRootTree_->hh_mass_kk.push_back(massUnder(nominalKaonMass, nominalKaonMass));
      bmmRootTree_->hh_mass_pipi.push_back(mPiPi);
      bmmRootTree_->hh_mass_pk.push_back(massUnder(nominalProtonMass, nominalKaonMass));
      bmmRootTree_->hh_mass_kp.push_back(massUnder(nominalKaonMass, nominalProtonMass));
      bmmRootTree_->hh_mass_ppi.push_back(massUnder(nominalProtonMass, nominalPionMass));
      bmmRootTree_->hh_mass_pip.push_back(massUnder(nominalPionMass, nominalProtonMass));

      std::vector<const reco::Track*> candTracks;
      candTracks.push_back(&t1);
      candTracks.push_back(&t2);
      const bmm::IsolationObservables iso = computeIsolation(fit, tracks, candTracks, pv, ttBuilder);
      bmmRootTree_->hh_iso05.push_back(iso.iso05);
      bmmRootTree_->hh_docatrk.push_back(iso.docatrk);
      bmmRootTree_->hh_closetrk.push_back(iso.closetrk);

      int g1Id = 0, g2Id = 0, gBId = 0, gCat = bmm::kUnknown;
      if (isMCstudy_ && genParticles.isValid()) {
        const reco::Candidate* g1 = genMatchTrack(*c1, genParticles);
        const reco::Candidate* g2 = genMatchTrack(*c2, genParticles);
        if (g1) g1Id = g1->pdgId();
        if (g2) g2Id = g2->pdgId();
        if (g1 && g2 && g1->numberOfMothers() && g2->numberOfMothers()) {
          const reco::Candidate* m1 = g1->mother(0);
          if (m1 == g2->mother(0) && m1 && isBHadron(abs(m1->pdgId()))) {
            gBId = m1->pdgId();
            gCat = classifyGenDecay(*m1);
          }
        }
      }
      bmmRootTree_->hh_trk1_gen_pdgId.push_back(g1Id);
      bmmRootTree_->hh_trk2_gen_pdgId.push_back(g2Id);
      bmmRootTree_->hh_gen_pdgId.push_back(gBId);
      bmmRootTree_->hh_gen_cat.push_back(gCat);
    }
  }
  (void)bs;
}

// ===========================================================================
//  generator level
// ===========================================================================
const std::set<int>& BMMAnalyzer::bHadronIds() {
  // b mesons, b baryons and bottomonium, as in BsToJpsiPhiAnalysis
  static const std::set<int> ids = {
      511, 521, 10511, 10521, 513, 523, 10513, 10523, 20513, 20523, 515, 525,
      531, 10531, 533, 10533, 20533, 535,
      541, 10541, 543, 10543, 20543, 545,
      551, 10551, 100551, 110551, 200551, 210551,
      553, 10553, 20553, 30553, 100553, 110553, 120553, 130553,
      200553, 210553, 220553, 300553, 9000553, 9010553,
      555, 10555, 20555, 100555, 110555, 120555, 200555,
      557, 100557,
      5122, 5112, 5212, 5222, 5114, 5214, 5224,
      5132, 5232, 5312, 5322, 5314, 5324, 5332, 5334,
      5142, 5242, 5412, 5422, 5414, 5424,
      5342, 5432, 5434, 5442, 5444,
      5512, 5522, 5514, 5524, 5532, 5542, 5544, 554};
  return ids;
}

bool BMMAnalyzer::isBHadron(int pdgId) {
  return bHadronIds().count(abs(pdgId)) > 0;
}

// Follow a b hadron down through mixing (B0 <-> B0bar, Bs <-> Bsbar) and
// through excited-state cascades, and return the b hadron that actually
// decays to the final state.
const reco::Candidate* BMMAnalyzer::resolveMixing(const reco::Candidate& b, bool& isMixed) const {
  isMixed = false;
  const reco::Candidate* cur = &b;
  // Guard against pathological loops in the generator record.
  for (int depth = 0; depth < 20; ++depth) {
    const reco::Candidate* bdau = nullptr;
    for (size_t i = 0; i < cur->numberOfDaughters(); ++i) {
      const reco::Candidate* dau = cur->daughter(i);
      if (dau && isBHadron(dau->pdgId())) { bdau = dau; break; }
    }
    if (!bdau) break;
    if (cur->pdgId() == -bdau->pdgId()) isMixed = true;
    cur = bdau;
  }
  return cur;
}

int BMMAnalyzer::classifyGenDecay(const reco::Candidate& b) const {
  const int mother = abs(b.pdgId());

  std::vector<int> daus;          // |pdgId| of the non-photon daughters
  bool hasHardPhoton = false;
  for (size_t i = 0; i < b.numberOfDaughters(); ++i) {
    const reco::Candidate* d = b.daughter(i);
    if (!d) continue;
    if (d->pdgId() == 22) {
      // A soft photon is final-state radiation; a hard one is the photon of
      // Bs -> mu mu gamma.
      if (d->pt() > 0.5) hasHardPhoton = true;
      continue;
    }
    daus.push_back(abs(d->pdgId()));
  }
  std::sort(daus.begin(), daus.end());

  auto is = [&](std::vector<int> want) {
    std::sort(want.begin(), want.end());
    return daus == want;
  };

  switch (mother) {
    case 511:  // B0
      if (is({13, 13}))       return bmm::kB0ToMuMu;
      if (is({321, 211}))     return bmm::kB0ToKPi;
      if (is({211, 211}))     return bmm::kB0ToPiPi;
      if (is({321, 321}))     return bmm::kB0ToKK;
      if (is({443, 313}))     return bmm::kB0ToJpsiKstar;
      if (is({443, 310}) || is({443, 311})) return bmm::kB0ToJpsiKs;
      if (is({211, 13, 14}))  return bmm::kB0ToPiMuNu;
      if (is({313, 13, 13}))  return bmm::kB0ToKstarMuMu;
      break;
    case 531:  // Bs
      if (is({13, 13}))       return hasHardPhoton ? bmm::kBsToMuMuGamma : bmm::kBsToMuMu;
      if (is({321, 321}))     return bmm::kBsToKK;
      if (is({321, 211}))     return bmm::kBsToKPi;
      if (is({211, 211}))     return bmm::kBsToPiPi;
      if (is({443, 333}))     return bmm::kBsToJpsiPhi;
      if (is({321, 13, 14}))  return bmm::kBsToKMuNu;
      if (is({333, 13, 13}))  return bmm::kBsToPhiMuMu;
      break;
    case 521:  // B+
      if (is({443, 321}))     return bmm::kBuToJpsiK;
      if (is({443, 323}))     return bmm::kBuToJpsiKstar;
      if (is({321, 13, 13}))  return bmm::kBuToKMuMu;
      if (is({211, 13, 13}))  return bmm::kBuToPiMuMu;
      if (is({321, 111}))     return bmm::kBuToKPi0;
      break;
    case 5122:  // Lambda_b
      if (is({2212, 321}))    return bmm::kLbToPK;
      if (is({2212, 211}))    return bmm::kLbToPPi;
      if (is({2212, 13, 14})) return bmm::kLbToPMuNu;
      if (is({3122, 13, 13})) return bmm::kLbToLambdaMuMu;
      break;
    default:
      break;
  }

  const int nMuons = (int)std::count(daus.begin(), daus.end(), 13);
  if (nMuons >= 2) return bmm::kBToMuMuX;
  if (std::find(daus.begin(), daus.end(), 443) != daus.end()) return bmm::kBToJpsiX;
  return bmm::kOther;
}

void BMMAnalyzer::fillMCInfo(const edm::Handle<edm::View<reco::GenParticle> >& genParticles) {

  int nB = 0;
  int hasSignal = 0;
  int signalCat = bmm::kUnknown;

  for (size_t i = 0; i < genParticles->size(); ++i) {
    const reco::GenParticle& gp = (*genParticles)[i];
    if (!isBHadron(gp.pdgId())) continue;

    // Only the head of each b-hadron chain: anything whose mother is itself
    // a b hadron is reached by walking down from that head.
    const reco::Candidate* mother = gp.numberOfMothers() ? gp.mother(0) : nullptr;
    if (mother && isBHadron(mother->pdgId())) continue;

    bool isMixed = false;
    const reco::Candidate* decayB = resolveMixing(gp, isMixed);
    if (!decayB) continue;
    if (decayB->numberOfDaughters() == 0) continue;

    const int cat = classifyGenDecay(*decayB);

    // Production vertex from the head of the chain, decay vertex from the
    // production point of the daughters of the b hadron that actually decays:
    // for a mixed B0 the two are separated by the full oscillation path, and
    // taking the head keeps the total proper time.
    const double pvx = gp.vx(), pvy = gp.vy(), pvz = gp.vz();
    const reco::Candidate* firstDau = decayB->daughter(0);
    const double svx = firstDau->vx(), svy = firstDau->vy(), svz = firstDau->vz();

    const double dx = svx - pvx, dy = svy - pvy, dz = svz - pvz;
    const double lxy = sqrt(dx * dx + dy * dy);
    const double l3d = sqrt(dx * dx + dy * dy + dz * dz);
    const double px = gp.px(), py = gp.py(), pz = gp.pz();
    const double pt = sqrt(px * px + py * py);
    const double pm = sqrt(px * px + py * py + pz * pz);
    const double mass = gp.mass();

    bmmRootTree_->gen_pdgId.push_back(gp.pdgId());
    bmmRootTree_->gen_status.push_back(gp.status());
    bmmRootTree_->gen_mother_pdgId.push_back(mother ? mother->pdgId() : 0);
    bmmRootTree_->gen_nDau.push_back((int)decayB->numberOfDaughters());
    bmmRootTree_->gen_pt.push_back(gp.pt());
    bmmRootTree_->gen_eta.push_back(gp.eta());
    bmmRootTree_->gen_phi.push_back(gp.phi());
    bmmRootTree_->gen_mass.push_back(mass);
    bmmRootTree_->gen_prod_x.push_back(pvx);
    bmmRootTree_->gen_prod_y.push_back(pvy);
    bmmRootTree_->gen_prod_z.push_back(pvz);
    bmmRootTree_->gen_vtx_x.push_back(svx);
    bmmRootTree_->gen_vtx_y.push_back(svy);
    bmmRootTree_->gen_vtx_z.push_back(svz);
    bmmRootTree_->gen_lxy.push_back(lxy);
    bmmRootTree_->gen_l3d.push_back(l3d);
    bmmRootTree_->gen_ct2D.push_back((pt > 0.) ? lxy * mass / pt : kNoVal);
    bmmRootTree_->gen_ct3D.push_back((pm > 0.) ? l3d * mass / pm : kNoVal);
    bmmRootTree_->gen_tau.push_back((pm > 0.) ? l3d * mass / pm / kCcmPerPs : kNoVal);
    bmmRootTree_->gen_cat.push_back(cat);
    bmmRootTree_->gen_isMixed.push_back(isMixed ? 1 : 0);
    bmmRootTree_->gen_iniFlavour.push_back(gp.pdgId() > 0 ? 1 : -1);
    bmmRootTree_->gen_endFlavour.push_back(decayB->pdgId() > 0 ? 1 : -1);

    int dauIds[4] = {0, 0, 0, 0};
    for (size_t d = 0; d < decayB->numberOfDaughters() && d < 4; ++d)
      dauIds[d] = decayB->daughter(d)->pdgId();
    bmmRootTree_->gen_dau1_pdgId.push_back(dauIds[0]);
    bmmRootTree_->gen_dau2_pdgId.push_back(dauIds[1]);
    bmmRootTree_->gen_dau3_pdgId.push_back(dauIds[2]);
    bmmRootTree_->gen_dau4_pdgId.push_back(dauIds[3]);

    // ---- the two muons, when the decay has them ----
    const reco::Candidate* mup = nullptr;
    const reco::Candidate* mum = nullptr;
    for (size_t d = 0; d < decayB->numberOfDaughters(); ++d) {
      const reco::Candidate* dd = decayB->daughter(d);
      if (!dd || abs(dd->pdgId()) != 13) continue;
      if (dd->charge() > 0) mup = dd; else mum = dd;
    }
    bmmRootTree_->gen_mup_pt.push_back(mup ? mup->pt() : kNoVal);
    bmmRootTree_->gen_mup_eta.push_back(mup ? mup->eta() : kNoVal);
    bmmRootTree_->gen_mup_phi.push_back(mup ? mup->phi() : kNoVal);
    bmmRootTree_->gen_mum_pt.push_back(mum ? mum->pt() : kNoVal);
    bmmRootTree_->gen_mum_eta.push_back(mum ? mum->eta() : kNoVal);
    bmmRootTree_->gen_mum_phi.push_back(mum ? mum->phi() : kNoVal);

    const bool inAcc = mup && mum &&
                       mup->pt() > MuonPtCut_ && fabs(mup->eta()) < MuonEtaCut_ &&
                       mum->pt() > MuonPtCut_ && fabs(mum->eta()) < MuonEtaCut_;
    bmmRootTree_->gen_inAcc.push_back(inAcc ? 1 : 0);

    if (cat == bmm::kB0ToMuMu || cat == bmm::kBsToMuMu) {
      hasSignal = 1;
      signalCat = cat;
    }
    ++nB;
  }

  bmmRootTree_->gen_n          = nB;
  bmmRootTree_->gen_hasSignal  = hasSignal;
  bmmRootTree_->gen_signal_cat = signalCat;
}

const reco::Candidate* BMMAnalyzer::genMatchTrack(
    const reco::Candidate& track,
    const edm::Handle<edm::View<reco::GenParticle> >& genParticles) const {
  if (!genParticles.isValid()) return nullptr;

  const reco::Candidate* best = nullptr;
  double bestDR = 0.03;
  for (size_t i = 0; i < genParticles->size(); ++i) {
    const reco::GenParticle& gp = (*genParticles)[i];
    if (gp.status() != 1 && gp.numberOfDaughters() != 0) continue;
    if (gp.charge() != track.charge()) continue;
    if (fabs(gp.pt() - track.pt()) > 0.15 * track.pt()) continue;
    const double dR = reco::deltaR(gp.eta(), gp.phi(), track.eta(), track.phi());
    if (dR < bestDR) { bestDR = dR; best = &gp; }
  }
  return best;
}

bool BMMAnalyzer::MCmatching(const reco::Candidate& particle,
                             const edm::Handle<edm::View<reco::GenParticle> >& genParticles,
                             int& particlemcId, int& particlemomId, int& particlegmomId,
                             int condMom, int condGMom) const {
  particlemcId = -999999;
  particlemomId = -999999;
  particlegmomId = -999999;

  const reco::Candidate* gp = genMatchTrack(particle, genParticles);
  if (!gp) return false;
  particlemcId = gp->pdgId();
  const reco::Candidate* mom = gp->numberOfMothers() ? gp->mother(0) : nullptr;
  if (!mom) return false;
  particlemomId = mom->pdgId();
  const reco::Candidate* gmom = mom->numberOfMothers() ? mom->mother(0) : nullptr;
  if (gmom) particlegmomId = gmom->pdgId();

  return (abs(particlemomId) == condMom && abs(particlegmomId) == condGMom);
}

bool BMMAnalyzer::MCmatchingB0MuMu(const reco::Candidate& muParticle,
                                   const edm::Handle<edm::View<reco::GenParticle> >& genParticles,
                                   int& particlemcId, int& particlemomId, int condMom) const {
  particlemcId = -999999;
  particlemomId = -999999;

  const reco::Candidate* gp = genMatchTrack(muParticle, genParticles);
  if (!gp) return false;
  particlemcId = gp->pdgId();
  if (abs(particlemcId) != 13) return false;
  const reco::Candidate* mom = gp->numberOfMothers() ? gp->mother(0) : nullptr;
  if (!mom) return false;
  particlemomId = mom->pdgId();
  return abs(particlemomId) == condMom;
}

// Ancestry codes, following BsToJpsiPhiAnalysis. The simple code says only
// what kind of hadron the muon comes from; the full code distinguishes the
// b -> mu, b -> c -> mu and light-hadron-decay-in-flight paths that drive the
// combinatorial and misidentification backgrounds.
short int BMMAnalyzer::FindMuonMCSimpleCode(
    const pat::Muon& theMu,
    const edm::Handle<edm::View<reco::GenParticle> >& genParticles) const {
  const reco::Candidate* gp = genMatchTrack(theMu, genParticles);
  if (!gp) return -1;
  if (abs(gp->pdgId()) != 13) return 0;
  const reco::Candidate* mom = gp->numberOfMothers() ? gp->mother(0) : nullptr;
  if (!mom) return 0;
  const int momId = abs(mom->pdgId());
  if (isBHadron(momId)) return 1;                              // b -> mu
  if (momId >= 400 && momId < 500) return 2;                   // c -> mu
  if (momId >= 4000 && momId < 5000) return 2;                 // charm baryon
  if (momId == 211 || momId == 321) return 3;                  // decay in flight
  if (momId == 15) return 4;                                   // tau
  return 5;
}

short int BMMAnalyzer::FindMuonMCCode(
    const pat::Muon& theMu,
    const edm::Handle<edm::View<reco::GenParticle> >& genParticles) const {
  const reco::Candidate* gp = genMatchTrack(theMu, genParticles);
  if (!gp) return -1;
  if (abs(gp->pdgId()) != 13) return 0;

  const reco::Candidate* mom = gp->numberOfMothers() ? gp->mother(0) : nullptr;
  if (!mom) return 0;
  const int momId = abs(mom->pdgId());

  const reco::Candidate* gmom = mom->numberOfMothers() ? mom->mother(0) : nullptr;
  const int gmomId = gmom ? abs(gmom->pdgId()) : 0;

  const bool momIsB = isBHadron(momId);
  const bool momIsC = (momId >= 400 && momId < 500) || (momId >= 4000 && momId < 5000);
  const bool gmomIsB = gmom && isBHadron(gmomId);

  if (momIsB) return 1;                    // direct b -> mu
  if (momIsC && gmomIsB) return 2;         // b -> c -> mu
  if (momIsC) return 3;                    // prompt c -> mu
  if (momId == 443) return gmomIsB ? 4 : 5;   // J/psi from B, or prompt J/psi
  if (momId == 211 || momId == 321) return gmomIsB ? 6 : 7;  // decay in flight
  if (momId == 15) return 8;
  return 9;
}

int BMMAnalyzer::FindMuonAncestor(
    const pat::Muon& theMu,
    const edm::Handle<edm::View<reco::GenParticle> >& genParticles) const {
  const reco::Candidate* gp = genMatchTrack(theMu, genParticles);
  if (!gp) return 0;
  const reco::Candidate* cur = gp;
  for (int depth = 0; depth < 50 && cur->numberOfMothers(); ++depth) {
    cur = cur->mother(0);
    if (!cur) break;
    if (isBHadron(cur->pdgId())) return cur->pdgId();
  }
  return 0;
}

short int BMMAnalyzer::LookForMotherString(const reco::GenParticle& theGenP) const {
  const reco::Candidate* cur = &theGenP;
  for (int depth = 0; depth < 50 && cur->numberOfMothers(); ++depth) {
    cur = cur->mother(0);
    if (!cur) break;
    const int id = abs(cur->pdgId());
    if (id == 92 || id == 91) return 1;   // string / cluster fragmentation
    if (isBHadron(id)) return 2;
  }
  return 0;
}

int BMMAnalyzer::LookForMotherStringId(const reco::GenParticle& theGenP) const {
  const reco::Candidate* cur = &theGenP;
  for (int depth = 0; depth < 50 && cur->numberOfMothers(); ++depth) {
    cur = cur->mother(0);
    if (!cur) break;
    const int id = abs(cur->pdgId());
    if (id == 92 || id == 91) return cur->pdgId();
  }
  return 0;
}

// ===========================================================================
//  end of job
// ===========================================================================
void BMMAnalyzer::endJob() {

  if (genXsec_ > 0. && filterEff_ > 0. && event_counter_ > 0) {
    lumiEquivalent_ = event_counter_ / (genXsec_ * filterEff_);
    const double relSigma = genXsecErr_ / genXsec_;
    const double relEff   = filterEffErr_ / filterEff_;
    lumiEquivalentErr_ = lumiEquivalent_ * sqrt(relSigma * relSigma + relEff * relEff);
  }

  bmmRootTree_->GenXsec           = genXsec_;
  bmmRootTree_->GenXsecErr        = genXsecErr_;
  bmmRootTree_->FilterEff         = filterEff_;
  bmmRootTree_->FilterEffErr      = filterEffErr_;
  bmmRootTree_->LumiEquivalent    = lumiEquivalent_;
  bmmRootTree_->LumiEquivalentErr = lumiEquivalentErr_;
  bmmRootTree_->nEventsProcessed  = event_counter_;
  bmmRootTree_->fillRunTree();

  edm::LogInfo("BMMAnalyzer")
      << "\n=================== BMMAnalyzer summary ===================\n"
      << "  events processed        : " << event_counter_  << "\n"
      << "  dimuon candidates       : " << dimuon_counter_ << "\n"
      << "  B+ -> J/psi K+          : " << bkmm_counter_   << "\n"
      << "  Bs -> J/psi phi         : " << bkkmm_counter_  << "\n"
      << "  two-body hadronic       : " << hh_counter_     << "\n"
      << "  GenXsec                 : " << genXsec_ << " +/- " << genXsecErr_ << "\n"
      << "  FilterEff               : " << filterEff_ << " +/- " << filterEffErr_ << "\n"
      << "  LumiEquivalent          : " << lumiEquivalent_ << " +/- " << lumiEquivalentErr_ << "\n"
      << "===========================================================";

  bmmRootTree_->writeFile();
  delete bmmRootTree_;
  bmmRootTree_ = nullptr;
  delete muonMVAIDProducer_;
  muonMVAIDProducer_ = nullptr;
}

// ===========================================================================
//  configuration description
//
//  Every parameter the module reads is declared here with the default the
//  analysis actually uses, so that a cfg is validated rather than silently
//  accepted, a typo in a parameter name is a configuration error instead of a
//  cut that quietly reverts, and the module is constructible with no explicit
//  parameters (which is what the framework unit test relies on).
//
//  xgboost_models and xgboost_variable_names are consumed by MuonMVAID out of
//  the same ParameterSet, so they have to be declared here too.
// ===========================================================================
void BMMAnalyzer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;

  // ---- running mode ----
  desc.add<bool>("isMCstudy", true)
      ->setComment("read generator information and fill the gen_ block");
  desc.add<bool>("isMINIAOD", true)
      ->setComment("input is MINIAOD; the module supports no other format");
  desc.add<bool>("verbose", false);
  desc.addUntracked<std::string>("outputFile", "bmmNtuple.root");

  // ---- input collections ----
  desc.add<edm::InputTag>("genParticlesLabel", edm::InputTag("prunedGenParticles"));
  desc.add<edm::InputTag>("MuonTag", edm::InputTag("slimmedMuons"));
  desc.add<edm::InputTag>("pfCandTag", edm::InputTag("packedPFCandidates"));
  desc.add<edm::InputTag>("lostTrackTag", edm::InputTag("lostTracks"))
      ->setComment("recovers low-pT kaons for the normalization and hadronic channels");
  desc.add<edm::InputTag>("PUInfo", edm::InputTag("slimmedAddPileupInfo"));
  desc.add<edm::InputTag>("vertexBeamSpot", edm::InputTag("offlineBeamSpot"));
  desc.add<edm::InputTag>("primaryvertex", edm::InputTag("offlineSlimmedPrimaryVertices"));
  desc.add<edm::InputTag>("triggerbits", edm::InputTag("TriggerResults", "", "HLT"));
  desc.add<edm::InputTag>("triggerobjects", edm::InputTag("slimmedPatTrigger"));
  desc.add<edm::InputTag>("triggerPrescales", edm::InputTag("patTrigger"));
  desc.addUntracked<std::string>("HLTprocess", "HLT");

  // ---- trigger ----
  desc.add<std::vector<std::string> >(
          "triggerPaths",
          {"HLT_DoubleMu4_3_LowMass",
           "HLT_DoubleMu4_LowMass_Displaced",
           "HLT_DoubleMu4_3_Bs",
           "HLT_DoubleMu4_3_Jpsi",
           "HLT_DoubleMu4_Jpsi_Displaced",
           "HLT_DoubleMu4_Jpsi_NoVertexing",
           "HLT_DoubleMu4_JpsiTrk_Displaced",
           "HLT_DoubleMu4_JpsiTrkTrk_Displaced",
           "HLT_Mu4_L1DoubleMu"})
      ->setComment("base path names without the _v suffix; the version present "
                   "in each event's menu is resolved at run time. One decision, "
                   "prescale and per-muon match branch is booked per entry");

  // ---- muon preselection ----
  desc.add<double>("MuonPtCut", 2.0);
  desc.add<double>("MuonEtaCut", 2.4);
  desc.add<double>("muMVACut", 0.83)
      ->setComment("working point of the Run3 soft-muon MVA, stored not applied");
  desc.add<bool>("recoverLowPtMuons", true)
      ->setComment("recover muons whose inner track slimming dropped, using the "
                   "pseudoTrack of the linked packedPFCandidate. Adds efficiency "
                   "at low pT at the cost of a degraded vertex resolution for "
                   "those candidates; see mu_trackSource. Set false for the "
                   "systematic cross-check");

  // ---- dimuon candidate ----
  desc.add<double>("MinDimuonMass", 2.8)
      ->setComment("reaches down to the J/psi so the normalization and control "
                   "channels are built from the same dimuon candidates");
  desc.add<double>("MaxDimuonMass", 6.0);
  desc.add<double>("DimuonVtxProbCut", 0.005)
      ->setComment("vertex-fit probability floor, applied to every candidate block");

  // ---- resonances ----
  desc.add<double>("JpsiMassWindowBeforeFit", 0.150);
  desc.add<double>("JpsiMassWindowAfterFit", 0.150)
      ->setComment("applied to the unconstrained fitted dimuon mass before the "
                   "pair is reused as the J/psi of B+ -> J/psi K+ or Bs -> J/psi phi");
  desc.add<double>("JpsiPtCut", 6.0);
  desc.add<double>("PhiMassWindowBeforeFit", 0.030);
  desc.add<double>("PhiMassWindowAfterFit", 0.020)
      ->setComment("applied to the K K mass from the refitted daughters; the phi "
                   "is not mass constrained in the fit, only the J/psi is");

  // ---- tracks ----
  desc.add<double>("KaonTrackPtCut", 0.7);
  desc.add<double>("HadronTrackPtCut", 1.0);
  desc.add<double>("HadronPairPtCut", 5.0);
  desc.add<double>("TrackIsoCone", 0.7)
      ->setComment("cone of the wide isolation variable, ATLAS I_0.7");

  // ---- B mass windows before the fit ----
  desc.add<double>("BdLowerMassCutBeforeFit", 4.9);
  desc.add<double>("BdUpperMassCutBeforeFit", 6.0);
  desc.add<double>("BsLowerMassCutBeforeFit", 4.9);
  desc.add<double>("BsUpperMassCutBeforeFit", 6.0);
  desc.add<double>("BuLowerMassCutBeforeFit", 4.8);
  desc.add<double>("BuUpperMassCutBeforeFit", 6.0);

  // ---- candidate blocks ----
  desc.add<bool>("doNormalizationChannel", true)->setComment("B+ -> J/psi K+");
  desc.add<bool>("doControlChannel", true)->setComment("Bs -> J/psi phi");
  desc.add<bool>("doHadronicCandidates", true)
      ->setComment("two-body h h' candidates, the peaking background under the B0");

  // ---- PDG masses ----
  desc.add<double>("BdPDGMass", 5.27972);
  desc.add<double>("BpPDGMass", 5.27941);
  desc.add<double>("BsPDGMass", 5.36692);
  desc.add<double>("LbPDGMass", 5.61960);

  // ---- Run3 soft-muon MVA, read by MuonMVAID from this same ParameterSet ----
  desc.add<std::vector<std::string> >("xgboost_models", {"Run2022-20231030-1731-Event0"})
      ->setComment("model names under RareDiMuon/run3mvaid/data");
  desc.add<std::vector<std::string> >("xgboost_variable_names", {"run3muonmva"})
      ->setComment("must be the same length as xgboost_models");

  // addDefault rather than a named description: the cfg is free to choose any
  // module label and still be validated against this.
  descriptions.addDefault(desc);
}

DEFINE_FWK_MODULE(BMMAnalyzer);
