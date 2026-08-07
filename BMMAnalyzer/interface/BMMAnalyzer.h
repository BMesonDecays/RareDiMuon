#ifndef RareDiMuon_BMMAnalyzer_BMMAnalyzer_h
#define RareDiMuon_BMMAnalyzer_BMMAnalyzer_h

// ---------------------------------------------------------------------------
//  B0 -> mu+ mu- analysis ntupliser, MINIAOD.
//
//  Builds, per event:
//    - a preselected muon collection with identification, impact-parameter
//      and isolation observables;
//    - dimuon candidates with a kinematic vertex fit and the full set of
//      topological observables used by the B -> mu mu classifiers
//      (JHEP04(2019)098 table 1, and the CMS equivalents);
//    - B+ -> J/psi(mu mu) K+ candidates, the normalization channel;
//    - Bs -> J/psi(mu mu) phi(K K) candidates, the lifetime control channel;
//    - two-body hadronic candidates h+ h'-, reconstructed under every
//      relevant mass hypothesis including mu mu. These are the peaking
//      background for the B0: B0 -> K pi, Bs -> K K, B0 -> pi pi and
//      Lb -> p K / p pi migrate under the B0 peak when both hadrons are
//      misidentified as muons, and they are the dominant B0-specific
//      systematic;
//    - the generator-level b-hadron decay chain with per-hadron decay-channel
//      classification and proper decay length.
//
//  Lifetime and vertex machinery follows BsToJpsiPhiAnalysis; the trigger
//  section is the MINIAOD counterpart of the RadiativeAnalysis (AOD) one:
//  trigger::TriggerEvent does not exist in MINIAOD, so per-object path and
//  filter membership is read from pat::TriggerObjectStandAlone after
//  unpacking.
// ---------------------------------------------------------------------------

#include "RareDiMuon/BMMAnalyzer/interface/GlobalIncludes.h"
#include "RareDiMuon/BMMAnalyzer/interface/BMMRootTree.h"
#include "RareDiMuon/BMMAnalyzer/interface/KinematicConstrainedFit.h"
#include "RareDiMuon/run3mvaid/interface/MuonMVAID.h"

#include <memory>
#include <set>
#include <string>
#include <vector>

// Generator-level decay channel classification. Stored in gen_cat, and
// propagated to the reconstructed candidates through mm_gen_cat / hh_gen_cat.
namespace bmm {

  enum GenDecayChannel {
    kUnknown          = 0,
    // rare dimuon signal
    kB0ToMuMu         = 1,
    kBsToMuMu         = 2,
    kBsToMuMuGamma    = 3,
    // normalization and control channels
    kBuToJpsiK        = 10,
    kBsToJpsiPhi      = 11,
    kB0ToJpsiKstar    = 12,
    kBuToJpsiKstar    = 13,
    kB0ToJpsiKs       = 14,
    // two-body hadronic: the peaking background under the B0 peak
    kB0ToKPi          = 20,
    kB0ToPiPi         = 21,
    kB0ToKK           = 22,
    kBsToKK           = 23,
    kBsToKPi          = 24,
    kBsToPiPi         = 25,
    kLbToPK           = 26,
    kLbToPPi          = 27,
    kBuToKPi0         = 28,
    // partially reconstructed semileptonic: the low-mass shoulder
    kB0ToPiMuNu       = 30,
    kBsToKMuNu        = 31,
    kLbToPMuNu        = 32,
    kBuToPiMuMu       = 33,
    kB0ToKstarMuMu    = 34,
    kBsToPhiMuMu      = 35,
    kBuToKMuMu        = 36,
    kLbToLambdaMuMu   = 37,
    // catch-alls
    kBToMuMuX         = 50,
    kBToJpsiX         = 51,
    kOther            = 99
  };

  // Topological observables of a fitted decay vertex with respect to a
  // production vertex. Filled by BMMAnalyzer::computeVertexObservables.
  struct VertexObservables {
    bool  valid      = false;
    float lxy        = -9999999.f;
    float lxyErr     = -9999999.f;
    float slxy       = -9999999.f;
    float l3d        = -9999999.f;
    float l3dErr     = -9999999.f;
    float sl3d       = -9999999.f;
    float alpha      = -9999999.f;   // 3D pointing angle
    float alphaErr   = -9999999.f;
    float cosAlpha   = -9999999.f;
    float alpha2D    = -9999999.f;   // transverse pointing angle, ATLAS |alpha2D|
    float cosAlpha2D = -9999999.f;
    float dRflight   = -9999999.f;   // sqrt(alpha2D^2 + deta^2)
    float chi2PVSVxy = -9999999.f;   // ATLAS chi2_{PV,DV xy}
    float ct2D       = -9999999.f;
    float ct3D       = -9999999.f;
    float pvip       = -9999999.f;   // 3D IP of the B candidate w.r.t. the PV
    float pvipErr    = -9999999.f;
    float spvip      = -9999999.f;
  };

  // Where a muon's track came from.
  //
  // slimmedMuons drop the inner track of soft non-global muons, which is
  // precisely the population that carries the B0 -> mu mu signal. For those
  // the track is recovered from the linked pat::PackedCandidate, whose
  // pseudoTrack() is rebuilt from packed parameters: usable for vertexing,
  // but quantized, with an approximate covariance. Candidates built from a
  // recovered track therefore have a degraded vertex resolution, so the
  // provenance is stored per muon and must be propagated into any efficiency
  // or resolution study.
  enum MuonTrackSource {
    kMuTrackNone      = -1,
    kMuTrackInner     = 0,   // embedded inner track, full precision
    kMuTrackPFLinked  = 1,   // pseudoTrack of the linked packedPFCandidate
    kMuTrackPFMatched = 2    // pseudoTrack of a dR-matched packedPFCandidate
  };

  // Transverse-bending topology of a dimuon pair.
  //
  // In the solenoid field the two muons of an opposite-sign pair either bend
  // towards each other (cowboy) or away from each other (seagull). The two
  // classes are not a cosmetic split:
  //
  //   - cowboys have a systematically worse decay-vertex resolution, because
  //     the two helices cross at a shallow angle and the vertex is poorly
  //     constrained along the crossing direction;
  //   - the L1 double-muon seeds lose efficiency and start to ghost when the
  //     two muons converge at the muon stations, so the trigger efficiency of
  //     the two classes differs and has to be measured separately;
  //   - the background composition differs. Combinatorial background from two
  //     independent semileptonic b decays is close to charge-symmetric in the
  //     bending sense, whereas a genuine two-body decay of a boosted B and the
  //     low-mass resonant backgrounds populate the two classes unevenly.
  //
  // The classification depends on the field polarity, so the sign of B_z is
  // read from the event setup rather than assumed.
  enum DimuonTopology {
    kTopoUndefined    = 0,
    kCowboy           = 1,   // muons bend towards each other
    kSeagull          = 2,   // muons bend away from each other
    kTopoUnclassified = 3    // field off or too weak to define a bending sense
  };

  struct DimuonTopologyInfo {
    int   category     = kTopoUndefined;
    float dphiSigned   = -9999999.f;  // phi(mu+) - phi(mu-), wrapped, signed by the field polarity
    float dphiAbs      = -9999999.f;
    float deta         = -9999999.f;
    float dr           = -9999999.f;
    float openingAngle = -9999999.f;  // 3D angle between the two muon momenta
    float ptAsym       = -9999999.f;  // (pt_lead - pt_trail) / (pt_lead + pt_trail)
    float cosThetaStar = -9999999.f;  // mu+ direction in the dimuon rest frame
  };

  // Isolation and additional-track observables around a candidate.
  struct IsolationObservables {
    float iso05     = -9999999.f;
    float iso07     = -9999999.f;
    float trk1iso   = -9999999.f;
    float trk2iso   = -9999999.f;
    float docatrk   = -9999999.f;
    int   closetrk  = 0;   // extra tracks with DOCA to SV < 0.03 cm
    int   closetrk1 = 0;   //                              < 0.05 cm
    int   closetrk2 = 0;   //                              < 0.10 cm
    int   nTrkClose = 0;   // ATLAS N_xtrk^close, ln(chi2_{xtrk,DV}) < 1
  };

}  // namespace bmm

class BMMAnalyzer : public edm::one::EDAnalyzer<edm::one::SharedResources,
                                                edm::one::WatchRuns,
                                                edm::one::WatchLuminosityBlocks> {
public:
  explicit BMMAnalyzer(const edm::ParameterSet&);
  ~BMMAnalyzer() override;

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions);

  void beginJob() override;
  void analyze(const edm::Event&, const edm::EventSetup&) override;
  void endJob() override;
  void beginRun(const edm::Run&, const edm::EventSetup&) override;
  void endRun(const edm::Run&, const edm::EventSetup&) override;
  void beginLuminosityBlock(const edm::LuminosityBlock&, const edm::EventSetup&) override;
  void endLuminosityBlock(const edm::LuminosityBlock&, const edm::EventSetup&) override;

private:
  // ---- per-event stages, called in this order from analyze() ----
  void fillEventInfo(const edm::Event&);
  void fillBeamSpotAndVertices(const reco::BeamSpot& bs,
                               const std::vector<reco::Vertex>& vertices);
  void fillTriggerInfo(const edm::Event&,
                       const std::vector<pat::Muon>& selectedMuons);
  void fillMuons(const edm::Event&,
                 const std::vector<pat::Muon>& selectedMuons,
                 const std::vector<const reco::Track*>& muonTracks,
                 const std::vector<int>& muonTrackSource,
                 const std::vector<float>& softMva,
                 const reco::BeamSpot& bs,
                 const std::vector<reco::Vertex>& vertices,
                 const TransientTrackBuilder& ttBuilder,
                 const edm::Handle<edm::View<reco::GenParticle> >& genParticles);
  void buildDimuonCandidates(const edm::Event&,
                             const std::vector<pat::Muon>& selectedMuons,
                             const std::vector<const reco::Track*>& muonTracks,
                             const std::vector<const pat::PackedCandidate*>& tracks,
                             const reco::BeamSpot& bs,
                             const std::vector<reco::Vertex>& vertices,
                             const TransientTrackBuilder& ttBuilder,
                             const edm::Handle<edm::View<reco::GenParticle> >& genParticles);
  void buildBToJpsiKCandidates(int mmIndex,
                               const pat::Muon& mu1, const reco::Track& trk1,
                               const pat::Muon& mu2, const reco::Track& trk2,
                               const std::vector<const pat::PackedCandidate*>& tracks,
                               const std::vector<pat::Muon>& selectedMuons,
                               const reco::BeamSpot& bs,
                               const std::vector<reco::Vertex>& vertices,
                               const TransientTrackBuilder& ttBuilder);
  void buildBToJpsiPhiCandidates(int mmIndex,
                                 const pat::Muon& mu1, const reco::Track& trk1,
                                 const pat::Muon& mu2, const reco::Track& trk2,
                                 const std::vector<const pat::PackedCandidate*>& tracks,
                                 const reco::BeamSpot& bs,
                                 const std::vector<reco::Vertex>& vertices,
                                 const TransientTrackBuilder& ttBuilder);
  void buildHadronicCandidates(const std::vector<const pat::PackedCandidate*>& tracks,
                               const std::vector<pat::Muon>& selectedMuons,
                               const std::vector<float>& softMva,
                               const reco::BeamSpot& bs,
                               const std::vector<reco::Vertex>& vertices,
                               const TransientTrackBuilder& ttBuilder,
                               const edm::Handle<edm::View<reco::GenParticle> >& genParticles);
  void fillMCInfo(const edm::Handle<edm::View<reco::GenParticle> >& genParticles);

  // ---- shared computations ----
  bmm::VertexObservables computeVertexObservables(const KinematicConstrainedFit& fit,
                                                  const reco::Vertex& pv,
                                                  double pdgMass) const;
  bmm::IsolationObservables computeIsolation(const KinematicConstrainedFit& fit,
                                             const std::vector<const pat::PackedCandidate*>& tracks,
                                             const std::vector<const reco::Track*>& candTracks,
                                             const reco::Vertex& pv,
                                             const TransientTrackBuilder& ttBuilder) const;
  double CalculateCtErrvertex(const reco::Vertex& PV, const KinematicConstrainedFit& fit,
                              const GlobalVector& Ptvec, double Bmass) const;
  double CalculateCtErrbeamspot(const reco::BeamSpot& bs, const KinematicConstrainedFit& fit,
                                const GlobalVector& Ptvec, double Bmass) const;
  // 3D proper decay length weighted by the inverse PV+SV covariance ("MPV").
  void CalculateCtMPV(const reco::Vertex& PV, const KinematicConstrainedFit& fit,
                      double Bmass, double& ct, double& ctErr) const;
  double maxOtherVertexProb(const reco::TransientTrack& muTT,
                            const std::vector<const pat::PackedCandidate*>& tracks,
                            const std::vector<const reco::Track*>& veto,
                            const TransientTrackBuilder& ttBuilder) const;
  double twoTrackDOCA(const reco::TransientTrack& t1,
                      const reco::TransientTrack& t2) const;
  // Cowboy / seagull classification and the continuous variables that go with
  // it. bFieldZ is the solenoid field along z, in tesla, at the origin.
  bmm::DimuonTopologyInfo classifyDimuonTopology(const pat::Muon& mu1,
                                                 const pat::Muon& mu2,
                                                 double bFieldZ) const;

  // ---- primary-vertex association ----
  int  bestPVbySumPt2(const std::vector<reco::Vertex>& vertices) const;
  int  bestPVbyClosestZ(const std::vector<reco::Vertex>& vertices, double svz) const;
  int  bestPVbyPointingAngle(const std::vector<reco::Vertex>& vertices,
                             const GlobalPoint& sv, const GlobalVector& p) const;
  double minChi2ToAnyPV(const reco::TransientTrack& tt,
                        const std::vector<reco::Vertex>& vertices) const;

  // ---- selection ----
  bool isGoodMuon(const pat::Muon& mu) const;
  // A TrackRef is only usable if it is both set and resolvable: in MINIAOD a
  // reference left over from AOD satisfies isNonnull() but throws on
  // dereference.
  static bool usableTrackRef(const reco::TrackRef& ref) {
    return ref.isNonnull() && ref.isAvailable();
  }
  // Resolve the track to use for a muon, reporting its provenance in source
  // (a bmm::MuonTrackSource). Returns nullptr if no usable track exists.
  const reco::Track* resolveMuonTrack(
      const pat::Muon& mu,
      const edm::Handle<std::vector<pat::PackedCandidate> >& pfCandidates,
      int& source) const;
  bool isGoodTrack(const pat::PackedCandidate& cand) const;
  int  matchTrackToMuon(const pat::PackedCandidate& cand,
                        const std::vector<pat::Muon>& muons) const;

  // ---- generator level ----
  int  classifyGenDecay(const reco::Candidate& b) const;
  const reco::Candidate* resolveMixing(const reco::Candidate& b, bool& isMixed) const;
  bool MCmatching(const reco::Candidate& particle,
                  const edm::Handle<edm::View<reco::GenParticle> >& genParticles,
                  int& particlemcId, int& particlemomId, int& particlegmomId,
                  int condMom, int condGMom) const;
  bool MCmatchingB0MuMu(const reco::Candidate& muParticle,
                        const edm::Handle<edm::View<reco::GenParticle> >& genParticles,
                        int& particlemcId, int& particlemomId, int condMom) const;
  short int FindMuonMCCode(const pat::Muon& theMu,
                           const edm::Handle<edm::View<reco::GenParticle> >& genParticles) const;
  short int FindMuonMCSimpleCode(const pat::Muon& theMu,
                                 const edm::Handle<edm::View<reco::GenParticle> >& genParticles) const;
  int  FindMuonAncestor(const pat::Muon& theMu,
                        const edm::Handle<edm::View<reco::GenParticle> >& genParticles) const;
  short int LookForMotherString(const reco::GenParticle& theGenP) const;
  int  LookForMotherStringId(const reco::GenParticle& theGenP) const;
  const reco::Candidate* genMatchTrack(const reco::Candidate& track,
                                       const edm::Handle<edm::View<reco::GenParticle> >& genParticles) const;
  static bool isBHadron(int pdgId);

  // -------------------------------------------------------------------------
  bool          isMCstudy_;
  bool          isMINIAOD_;
  std::string   outputFile_;
  BMMRootTree*  bmmRootTree_;
  MuonMVAID*    muonMVAIDProducer_;

  edm::ParameterSet theConfig_;

  edm::EDGetTokenT<GenRunInfoProduct>                       generatorInfoTok;
  edm::EDGetTokenT<GenFilterInfo>                           genFilterTok;
  edm::EDGetTokenT<GenEventInfoProduct>                     genEventInfoTok;
  edm::EDGetTokenT<edm::View<reco::GenParticle> >           genParticlesTok;
  edm::EDGetTokenT<std::vector<pat::Muon> >                 MuonTagTok;
  edm::EDGetTokenT<std::vector<pat::PackedCandidate> >      PFCandTagTok;
  edm::EDGetTokenT<std::vector<pat::PackedCandidate> >      lostTrackTok;
  edm::EDGetTokenT<edm::View<PileupSummaryInfo> >           PUInfoTok;
  edm::EDGetTokenT<reco::BeamSpot>                          vertexBeamSpotTok;
  edm::EDGetTokenT<std::vector<reco::Vertex> >              primaryvertexTok;
  edm::EDGetTokenT<edm::TriggerResults>                     triggerbitsTok;
  edm::EDGetTokenT<pat::PackedTriggerPrescales>             prescaleTok;
  edm::EDGetTokenT<std::vector<pat::TriggerObjectStandAlone> > triggerobjTok;

  edm::ESGetToken<TransientTrackBuilder, TransientTrackRecord> trackBuilderTok;
  edm::ESGetToken<MagneticField, IdealMagneticFieldRecord>     theBFieldTok;

  std::vector<std::string> triggerPaths_;
  std::string              hltProcess_;

  // ---- selection parameters ----
  double MuonPtCut_;
  double MuonEtaCut_;
  double MuonMinDimuonMass_;
  double MuonMaxDimuonMass_;
  double DimuonVtxProbCut_;
  double JpsiMassWindowBeforeFit_;
  double JpsiMassWindowAfterFit_;
  double JpsiPtCut_;
  double PhiMassWindowBeforeFit_;
  double PhiMassWindowAfterFit_;
  double KaonTrackPtCut_;
  double HadronTrackPtCut_;
  double HadronPairPtCut_;
  double BsLowerMassCutBeforeFit_;
  double BsUpperMassCutBeforeFit_;
  double BdLowerMassCutBeforeFit_;
  double BdUpperMassCutBeforeFit_;
  double BuLowerMassCutBeforeFit_;
  double BuUpperMassCutBeforeFit_;
  double TrackIsoCone_;
  double muMVACut_;
  bool   recoverLowPtMuons_;
  bool   doHadronicCandidates_;
  bool   doNormalizationChannel_;
  bool   doControlChannel_;
  bool   verbose_;

  // ---- PDG masses, GeV ----
  const double nominalMuonMass;
  const double nominalKaonMass;
  const double nominalPionMass;
  const double nominalProtonMass;
  const double nominalElectronMass;
  const double nominalJpsiMass;
  const double nominalPsi2SMass;
  const double nominalPhiMass;
  double BdPDGMass_;
  double BuPDGMass_;
  double BsPDGMass_;
  double LbPDGMass_;

  // ---- job-level bookkeeping ----
  double   genXsec_;
  double   genXsecErr_;
  double   filterEff_;
  double   filterEffErr_;
  double   lumiEquivalent_;
  double   lumiEquivalentErr_;
  Long64_t event_counter_;
  Long64_t dimuon_counter_;
  Long64_t bkmm_counter_;
  Long64_t bkkmm_counter_;
  Long64_t hh_counter_;

  // Emitted at most once per job, so a systematic problem with the soft-muon
  // MVA is reported without flooding the log with one message per event.
  bool   softMvaWarningIssued_;

  // ---- per-event scratch, reset at the top of analyze() ----
  int    defaultPVIndex_;
  double bFieldZ_;
  double BSx, BSy, BSz;
  double BSdx, BSdy, BSdz;
  double BSdxdz, BSdydz;
  double PVx, PVy, PVz;
  double PVerrx, PVerry, PVerrz;

  static const std::set<int>& bHadronIds();
};
#endif
