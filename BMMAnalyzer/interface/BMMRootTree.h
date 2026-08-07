#ifndef RareDiMuon_BMMAnalyzer_BMMRootTree
#define RareDiMuon_BMMAnalyzer_BMMRootTree

#include <string>
#include <vector>
#include <map>
#include <TROOT.h>
#include <TTree.h>
#include <TFile.h>
#include <TChain.h>

// ---------------------------------------------------------------------------
//  Ntuple for the B0 -> mu+ mu- analysis (MINIAOD).
//
//  One entry per event. Everything that can appear more than once per event
//  is a vector branch; the candidate blocks index into each other through
//  *_index branches, so a dimuon candidate, the B+ -> J/psi K+ candidate
//  built on top of it and the muons it is made of can all be recovered.
//
//  Blocks
//    (event)   run / event / lumi, pileup, beamspot, primary vertices
//    HLT_*     path decisions and prescales, one branch per configured path
//    mu_       preselected muons
//    mm_       dimuon candidates            (signal:        B0/Bs -> mu mu)
//    bkmm_     mu mu + K candidates         (normalization: B+ -> J/psi K+)
//    bkkmm_    mu mu + K K candidates       (control:       Bs -> J/psi phi)
//    hh_       two-body hadronic candidates (peaking bkg:   B -> h h')
//    gen_      generator-level b hadrons and their decay chains
//
//  Job-level bookkeeping (cross section, filter efficiency, equivalent
//  luminosity) goes to a separate tree, BMMRunTree, written once at endJob.
//  It must not live in the event tree: filling the event tree from endJob
//  appends a junk entry to every candidate block.
// ---------------------------------------------------------------------------

class BMMRootTree {
public:
  BMMRootTree();
  ~BMMRootTree();

  void createTree(const std::string& filename,
                  const std::vector<std::string>& triggerPaths);
  void writeFile();
  void resetEntries();
  void fill();
  void fillRunTree();

  // Trigger accessors. Paths are the base names (no _v suffix) given at
  // construction; asking for an unknown path is a no-op rather than a crash.
  void setTriggerBit(const std::string& path, int decision);
  // Prescales are floating point: PackedTriggerPrescales only supports
  // double since the L1/HLT combined prescale need not be an integer.
  void setTriggerPrescale(const std::string& path, double prescale);
  void pushTriggerMatch(const std::string& path, int matched);

  // -------------------------------------------------------------- event ----
  Int_t      run;
  ULong64_t  event;
  Int_t      lumi;
  Int_t      npv;
  Int_t      nmuons;
  Int_t      ntracks;
  Int_t      ndimuons;
  Int_t      pu_ninteraction;
  Float_t    pu_ntrueinteraction;
  Float_t    genWeight;

  Int_t      isPV;
  Int_t      isBS;

  Float_t    BSx, BSy, BSz;
  Float_t    BSdx, BSdy, BSdz;
  Float_t    BSdxdz, BSdydz;
  Float_t    BSsigmaZ, BSdsigmaZ;
  Float_t    BSwidthX, BSwidthY;

  Float_t    PVx, PVy, PVz;
  Float_t    PVerrx, PVerry, PVerrz;
  Float_t    PVndof, PVchi2, PVsumpt2;
  Int_t      PVntracks;
  Float_t    PVcovariance[9];

  std::vector<float> pv_x, pv_y, pv_z, pv_zerr, pv_ndof, pv_chi2, pv_sumpt2;
  std::vector<int>   pv_ntrk;

  // --------------------------------------------------------------- muons ---
  std::vector<float> mu_pt, mu_eta, mu_phi;
  std::vector<int>   mu_charge;
  // bmm::MuonTrackSource: 0 embedded inner track, 1 or 2 recovered from a
  // packedPFCandidate pseudoTrack (degraded resolution)
  std::vector<int>   mu_trackSource;
  std::vector<int>   mu_isGlobal, mu_isTracker, mu_isPF, mu_isStandAlone;
  std::vector<int>   mu_isLoose, mu_isMedium, mu_isSoft, mu_isTight;
  std::vector<int>   mu_softCutBasedId;
  std::vector<float> mu_softMva;
  std::vector<int>   mu_softMvaPass;
  std::vector<float> mu_trkNormChi2, mu_glbNormChi2;
  std::vector<int>   mu_nPixHit, mu_nTrkLayer, mu_nValidTrkHit, mu_nMuonHit, mu_nMatchedStation;
  std::vector<int>   mu_nLostHitsInner, mu_nLostHitsOuter, mu_highPurity;
  std::vector<float> mu_segComp, mu_trkKink, mu_glbTrackProb, mu_trkValidFrac, mu_chi2LocalPosition;
  std::vector<float> mu_dxy, mu_dxyErr, mu_dxySig;
  std::vector<float> mu_dz, mu_dzErr, mu_dzSig;
  std::vector<float> mu_dxyBS, mu_dxyBSSig;
  std::vector<float> mu_ip3d, mu_ip3dErr, mu_ip3dSig;
  std::vector<float> mu_minChi2AnyPV;
  std::vector<float> mu_pfIsoChg03, mu_pfIsoNeu03, mu_pfIsoPho03, mu_pfIsoPU03;
  std::vector<float> mu_pfRelIso03, mu_pfRelIso04, mu_trkRelIso;
  std::vector<int>   mu_gen_pdgId, mu_gen_momPdgId, mu_gen_gmomPdgId;
  std::vector<float> mu_gen_pt, mu_gen_eta, mu_gen_phi;
  std::vector<int>   mu_simType, mu_simExtType, mu_simPdgId, mu_simMotherPdgId;
  std::vector<int>   mu_mcCode, mu_mcSimpleCode, mu_ancestorPdgId;

  // ------------------------------------------------- dimuon candidates -----
  std::vector<int>   mm_mu1_index, mm_mu2_index;
  std::vector<float> mm_mass, mm_pt, mm_eta, mm_phi;
  std::vector<int>   mm_kin_valid;
  std::vector<float> mm_kin_mass, mm_kin_masserr, mm_kin_pt, mm_kin_eta, mm_kin_phi;
  std::vector<float> mm_kin_vtx_x, mm_kin_vtx_y, mm_kin_vtx_z;
  std::vector<float> mm_kin_vtx_xErr, mm_kin_vtx_yErr, mm_kin_vtx_zErr;
  std::vector<float> mm_kin_vtx_chi2dof, mm_kin_vtx_prob;
  std::vector<float> mm_kin_lxy, mm_kin_lxyErr, mm_kin_slxy;
  std::vector<float> mm_kin_l3d, mm_kin_l3dErr, mm_kin_sl3d;
  std::vector<float> mm_kin_alpha, mm_kin_alphaErr, mm_kin_cosAlpha;
  std::vector<float> mm_kin_alpha2D, mm_kin_cosAlpha2D;
  std::vector<float> mm_kin_alphaBS, mm_kin_cosAlphaBS;
  std::vector<float> mm_kin_dRflight;
  std::vector<float> mm_kin_chi2PVSVxy;
  std::vector<float> mm_kin_ct2D, mm_kin_ctErr2D;
  std::vector<float> mm_kin_ct3D, mm_kin_ctErr3D;
  std::vector<float> mm_kin_ct2D_BS, mm_kin_ctErr2D_BS;
  std::vector<float> mm_kin_ct2D_closestZ, mm_kin_ctErr2D_closestZ;
  std::vector<float> mm_kin_ct2D_alpha, mm_kin_ctErr2D_alpha;
  std::vector<float> mm_kin_ctMPV, mm_kin_ctErrMPV;
  std::vector<float> mm_kin_tau, mm_kin_tauErr;
  std::vector<float> mm_kin_pvip, mm_kin_pvipErr, mm_kin_spvip;
  std::vector<int>   mm_kin_pv_index, mm_kin_pvz_index, mm_kin_pvalpha_index;
  std::vector<int>   mm_kin_pv_ntrk;
  std::vector<float> mm_doca;
  std::vector<float> mm_dphi, mm_deta, mm_dr;
  // transverse bending topology: mm_topology is bmm::DimuonTopology,
  // mm_cowboy is +1 for a cowboy and -1 for a seagull (0 if unclassified)
  std::vector<int>   mm_cowboy, mm_topology;
  std::vector<float> mm_dphiSigned, mm_openingAngle, mm_ptAsym, mm_cosThetaStar;
  std::vector<float> mm_m1iso, mm_m2iso, mm_iso05, mm_iso07;
  std::vector<int>   mm_closetrk, mm_closetrk1, mm_closetrk2, mm_nTrkClose;
  std::vector<float> mm_docatrk;
  std::vector<float> mm_otherVtxMaxProb, mm_otherVtxMaxProb1, mm_otherVtxMaxProb2;
  std::vector<float> mm_d0maxSig, mm_d0minSig, mm_plmin;
  std::vector<float> mm_mass_kpi, mm_mass_pik, mm_mass_kk, mm_mass_pipi, mm_mass_pk, mm_mass_kp;
  std::vector<int>   mm_gen_pdgId, mm_gen_cat, mm_gen_match;
  std::vector<float> mm_gen_mass, mm_gen_pt, mm_gen_eta, mm_gen_lxy, mm_gen_l3d, mm_gen_tau;

  // ------------------------------------ B+ -> J/psi K+  (normalization) ----
  std::vector<int>   bkmm_mm_index;
  std::vector<float> bkmm_kaon_pt, bkmm_kaon_eta, bkmm_kaon_phi;
  std::vector<int>   bkmm_kaon_charge;
  std::vector<float> bkmm_kaon_dxySig, bkmm_kaon_dzSig, bkmm_kaon_normChi2;
  std::vector<int>   bkmm_kaon_nPixHit, bkmm_kaon_nTrkLayer, bkmm_kaon_isMuon;
  std::vector<int>   bkmm_jpsimc_valid;
  std::vector<float> bkmm_jpsimc_mass, bkmm_jpsimc_masserr;
  std::vector<float> bkmm_jpsimc_pt, bkmm_jpsimc_eta, bkmm_jpsimc_phi;
  std::vector<float> bkmm_jpsimc_vtx_x, bkmm_jpsimc_vtx_y, bkmm_jpsimc_vtx_z;
  std::vector<float> bkmm_jpsimc_vtx_chi2dof, bkmm_jpsimc_vtx_prob;
  std::vector<float> bkmm_jpsimc_lxy, bkmm_jpsimc_slxy;
  std::vector<float> bkmm_jpsimc_l3d, bkmm_jpsimc_sl3d;
  std::vector<float> bkmm_jpsimc_alpha, bkmm_jpsimc_cosAlpha;
  std::vector<float> bkmm_jpsimc_ct2D, bkmm_jpsimc_ctErr2D, bkmm_jpsimc_ct3D;
  std::vector<float> bkmm_jpsimc_pvip, bkmm_jpsimc_spvip;
  std::vector<float> bkmm_nofit_mass;
  std::vector<float> bkmm_iso05, bkmm_docatrk;
  std::vector<int>   bkmm_closetrk;
  std::vector<int>   bkmm_gen_pdgId, bkmm_gen_match;

  // ------------------------------------------- Bs -> J/psi phi  (control) --
  std::vector<int>   bkkmm_mm_index;
  std::vector<float> bkkmm_kaon1_pt, bkkmm_kaon1_eta, bkkmm_kaon1_phi;
  std::vector<float> bkkmm_kaon2_pt, bkkmm_kaon2_eta, bkkmm_kaon2_phi;
  std::vector<int>   bkkmm_kaon1_charge, bkkmm_kaon2_charge;
  std::vector<float> bkkmm_phi_mass, bkkmm_phi_mass_fit;
  std::vector<int>   bkkmm_jpsimc_valid;
  std::vector<float> bkkmm_jpsimc_mass, bkkmm_jpsimc_masserr;
  std::vector<float> bkkmm_jpsimc_pt, bkkmm_jpsimc_eta, bkkmm_jpsimc_phi;
  std::vector<float> bkkmm_jpsimc_vtx_chi2dof, bkkmm_jpsimc_vtx_prob;
  std::vector<float> bkkmm_jpsimc_lxy, bkkmm_jpsimc_slxy;
  std::vector<float> bkkmm_jpsimc_l3d, bkkmm_jpsimc_sl3d;
  std::vector<float> bkkmm_jpsimc_alpha, bkkmm_jpsimc_cosAlpha;
  std::vector<float> bkkmm_jpsimc_ct2D, bkkmm_jpsimc_ctErr2D, bkkmm_jpsimc_ct3D;
  std::vector<float> bkkmm_jpsimc_pvip, bkkmm_jpsimc_spvip;
  std::vector<float> bkkmm_costheta, bkkmm_cospsi, bkkmm_phiangle;
  std::vector<int>   bkkmm_gen_match;

  // ---------------------------- two-body hadronic (peaking background) -----
  std::vector<float> hh_trk1_pt, hh_trk1_eta, hh_trk1_phi;
  std::vector<float> hh_trk2_pt, hh_trk2_eta, hh_trk2_phi;
  std::vector<int>   hh_trk1_charge, hh_trk2_charge;
  std::vector<float> hh_trk1_dxySig, hh_trk1_dzSig, hh_trk1_normChi2;
  std::vector<float> hh_trk2_dxySig, hh_trk2_dzSig, hh_trk2_normChi2;
  std::vector<int>   hh_trk1_nPixHit, hh_trk1_nTrkLayer, hh_trk1_highPurity;
  std::vector<int>   hh_trk2_nPixHit, hh_trk2_nTrkLayer, hh_trk2_highPurity;
  std::vector<int>   hh_trk1_muIndex, hh_trk2_muIndex;
  std::vector<float> hh_trk1_muSoftMva, hh_trk2_muSoftMva;
  std::vector<int>   hh_valid;
  std::vector<float> hh_pt, hh_eta, hh_phi;
  std::vector<float> hh_vtx_x, hh_vtx_y, hh_vtx_z;
  std::vector<float> hh_vtx_chi2dof, hh_vtx_prob;
  std::vector<float> hh_lxy, hh_slxy, hh_l3d, hh_sl3d;
  std::vector<float> hh_alpha, hh_cosAlpha;
  std::vector<float> hh_ct2D, hh_ctErr2D;
  std::vector<float> hh_doca;
  std::vector<float> hh_mass_mumu, hh_mass_kpi, hh_mass_pik, hh_mass_kk, hh_mass_pipi;
  std::vector<float> hh_mass_pk, hh_mass_kp, hh_mass_ppi, hh_mass_pip;
  std::vector<float> hh_iso05, hh_docatrk;
  std::vector<int>   hh_closetrk;
  std::vector<int>   hh_trk1_gen_pdgId, hh_trk2_gen_pdgId, hh_gen_pdgId, hh_gen_cat;

  // ----------------------------------------------------- generator level ---
  Int_t              gen_n;
  Int_t              gen_hasSignal;
  Int_t              gen_signal_cat;
  std::vector<int>   gen_pdgId, gen_status, gen_mother_pdgId, gen_nDau;
  std::vector<float> gen_pt, gen_eta, gen_phi, gen_mass;
  std::vector<float> gen_prod_x, gen_prod_y, gen_prod_z;
  std::vector<float> gen_vtx_x, gen_vtx_y, gen_vtx_z;
  std::vector<float> gen_lxy, gen_l3d, gen_ct2D, gen_ct3D, gen_tau;
  std::vector<int>   gen_cat;
  std::vector<int>   gen_dau1_pdgId, gen_dau2_pdgId, gen_dau3_pdgId, gen_dau4_pdgId;
  std::vector<int>   gen_isMixed, gen_iniFlavour, gen_endFlavour;
  std::vector<float> gen_mup_pt, gen_mup_eta, gen_mup_phi;
  std::vector<float> gen_mum_pt, gen_mum_eta, gen_mum_phi;
  std::vector<int>   gen_inAcc;

  // ------------------------------------------------- job-level bookkeeping -
  Double_t GenXsec, GenXsecErr;
  Double_t FilterEff, FilterEffErr;
  Double_t LumiEquivalent, LumiEquivalentErr;
  Long64_t nEventsProcessed;

private:
  void bookEventBranches();
  void bookMuonBranches();
  void bookDimuonBranches();
  void bookBKmmBranches();
  void bookBKKmmBranches();
  void bookHadronicBranches();
  void bookGenBranches();
  void bookTriggerBranches(const std::vector<std::string>& triggerPaths);

  // Registries, so resetEntries() cannot fall out of sync with the booking.
  std::vector<std::vector<float>*> fvecs_;
  std::vector<std::vector<int>*>   ivecs_;
  std::vector<Float_t*>            fscalars_;
  std::vector<Int_t*>              iscalars_;

  std::map<std::string, Int_t>              hltBit_;
  std::map<std::string, Float_t>            hltPrescale_;
  std::map<std::string, std::vector<int> >  hltMuMatch_;

  TFile* bmmFile_;
  TTree* bmmTree_;
  TTree* runTree_;
};

#endif
