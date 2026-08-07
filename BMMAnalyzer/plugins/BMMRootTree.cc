#include "RareDiMuon/BMMAnalyzer/interface/BMMRootTree.h"

#include <algorithm>

namespace {
  const Float_t kNoValF = -9999999.f;
  const Int_t   kNoValI = -9999999;
}

// Booking macros. The branch name is always taken from the member name, so
// the two can never drift apart, and every branch is registered for reset.
#define BOOK_I(name)  iscalars_.push_back(&name); bmmTree_->Branch(#name, &name, #name "/I");
#define BOOK_F(name)  fscalars_.push_back(&name); bmmTree_->Branch(#name, &name, #name "/F");
#define BOOK_VF(name) fvecs_.push_back(&name);    bmmTree_->Branch(#name, &name);
#define BOOK_VI(name) ivecs_.push_back(&name);    bmmTree_->Branch(#name, &name);

BMMRootTree::BMMRootTree()
    : bmmFile_(nullptr), bmmTree_(nullptr), runTree_(nullptr) {
  run = kNoValI;
  event = 0;
  lumi = kNoValI;
  GenXsec = kNoValF;
  GenXsecErr = kNoValF;
  FilterEff = kNoValF;
  FilterEffErr = kNoValF;
  LumiEquivalent = kNoValF;
  LumiEquivalentErr = kNoValF;
  nEventsProcessed = 0;
}

BMMRootTree::~BMMRootTree() {}

void BMMRootTree::createTree(const std::string& filename,
                             const std::vector<std::string>& triggerPaths) {
  bmmFile_ = new TFile(filename.c_str(), "RECREATE");
  const int bufsize = 256000;
  bmmTree_ = new TTree("BMMTree", "B -> mu mu candidates", bufsize);

  bookEventBranches();
  bookTriggerBranches(triggerPaths);
  bookMuonBranches();
  bookDimuonBranches();
  bookBKmmBranches();
  bookBKKmmBranches();
  bookHadronicBranches();
  bookGenBranches();

  // Job-level bookkeeping lives in its own tree, filled once at endJob.
  runTree_ = new TTree("BMMRunTree", "job-level bookkeeping");
  runTree_->Branch("GenXsec", &GenXsec, "GenXsec/D");
  runTree_->Branch("GenXsecErr", &GenXsecErr, "GenXsecErr/D");
  runTree_->Branch("FilterEff", &FilterEff, "FilterEff/D");
  runTree_->Branch("FilterEffErr", &FilterEffErr, "FilterEffErr/D");
  runTree_->Branch("LumiEquivalent", &LumiEquivalent, "LumiEquivalent/D");
  runTree_->Branch("LumiEquivalentErr", &LumiEquivalentErr, "LumiEquivalentErr/D");
  runTree_->Branch("nEventsProcessed", &nEventsProcessed, "nEventsProcessed/L");

  resetEntries();
}

// ---------------------------------------------------------------- event ----
void BMMRootTree::bookEventBranches() {
  bmmTree_->Branch("run", &run, "run/I");
  bmmTree_->Branch("event", &event, "event/l");
  bmmTree_->Branch("lumi", &lumi, "lumi/I");
  iscalars_.push_back(&run);
  iscalars_.push_back(&lumi);

  BOOK_I(npv);
  BOOK_I(nmuons);
  BOOK_I(ntracks);
  BOOK_I(ndimuons);
  BOOK_I(pu_ninteraction);
  BOOK_F(pu_ntrueinteraction);
  BOOK_F(genWeight);
  BOOK_I(isPV);
  BOOK_I(isBS);

  BOOK_F(BSx);      BOOK_F(BSy);      BOOK_F(BSz);
  BOOK_F(BSdx);     BOOK_F(BSdy);     BOOK_F(BSdz);
  BOOK_F(BSdxdz);   BOOK_F(BSdydz);
  BOOK_F(BSsigmaZ); BOOK_F(BSdsigmaZ);
  BOOK_F(BSwidthX); BOOK_F(BSwidthY);

  BOOK_F(PVx);    BOOK_F(PVy);    BOOK_F(PVz);
  BOOK_F(PVerrx); BOOK_F(PVerry); BOOK_F(PVerrz);
  BOOK_F(PVndof); BOOK_F(PVchi2); BOOK_F(PVsumpt2);
  BOOK_I(PVntracks);
  bmmTree_->Branch("PVcovariance", &PVcovariance, "PVcovariance[9]/F");

  BOOK_VF(pv_x);    BOOK_VF(pv_y);    BOOK_VF(pv_z);
  BOOK_VF(pv_zerr); BOOK_VF(pv_ndof); BOOK_VF(pv_chi2);
  BOOK_VF(pv_sumpt2);
  BOOK_VI(pv_ntrk);
}

// -------------------------------------------------------------- trigger ----
void BMMRootTree::bookTriggerBranches(const std::vector<std::string>& triggerPaths) {
  for (const std::string& path : triggerPaths) {
    // std::map guarantees reference stability, so the addresses handed to
    // TTree::Branch stay valid for the lifetime of the tree.
    hltBit_[path]      = kNoValI;
    hltPrescale_[path] = kNoValF;
    hltMuMatch_[path]  = std::vector<int>();

    bmmTree_->Branch(path.c_str(), &hltBit_[path], (path + "/I").c_str());
    const std::string psName = path + "_ps";
    bmmTree_->Branch(psName.c_str(), &hltPrescale_[path], (psName + "/F").c_str());
    const std::string matchName = "mu_hltmatch_" + path;
    bmmTree_->Branch(matchName.c_str(), &hltMuMatch_[path]);
  }
}

void BMMRootTree::setTriggerBit(const std::string& path, int decision) {
  auto it = hltBit_.find(path);
  if (it != hltBit_.end()) it->second = decision;
}

void BMMRootTree::setTriggerPrescale(const std::string& path, double prescale) {
  auto it = hltPrescale_.find(path);
  if (it != hltPrescale_.end()) it->second = (Float_t)prescale;
}

void BMMRootTree::pushTriggerMatch(const std::string& path, int matched) {
  auto it = hltMuMatch_.find(path);
  if (it != hltMuMatch_.end()) it->second.push_back(matched);
}

// ---------------------------------------------------------------- muons ----
void BMMRootTree::bookMuonBranches() {
  BOOK_VF(mu_pt); BOOK_VF(mu_eta); BOOK_VF(mu_phi);
  BOOK_VI(mu_charge);
  BOOK_VI(mu_trackSource);
  BOOK_VI(mu_isGlobal); BOOK_VI(mu_isTracker); BOOK_VI(mu_isPF); BOOK_VI(mu_isStandAlone);
  BOOK_VI(mu_isLoose); BOOK_VI(mu_isMedium); BOOK_VI(mu_isSoft); BOOK_VI(mu_isTight);
  BOOK_VI(mu_softCutBasedId);
  BOOK_VF(mu_softMva);
  BOOK_VI(mu_softMvaPass);
  BOOK_VF(mu_trkNormChi2); BOOK_VF(mu_glbNormChi2);
  BOOK_VI(mu_nPixHit); BOOK_VI(mu_nTrkLayer); BOOK_VI(mu_nValidTrkHit);
  BOOK_VI(mu_nMuonHit); BOOK_VI(mu_nMatchedStation);
  BOOK_VI(mu_nLostHitsInner); BOOK_VI(mu_nLostHitsOuter); BOOK_VI(mu_highPurity);
  BOOK_VF(mu_segComp); BOOK_VF(mu_trkKink); BOOK_VF(mu_glbTrackProb);
  BOOK_VF(mu_trkValidFrac); BOOK_VF(mu_chi2LocalPosition);
  BOOK_VF(mu_dxy); BOOK_VF(mu_dxyErr); BOOK_VF(mu_dxySig);
  BOOK_VF(mu_dz); BOOK_VF(mu_dzErr); BOOK_VF(mu_dzSig);
  BOOK_VF(mu_dxyBS); BOOK_VF(mu_dxyBSSig);
  BOOK_VF(mu_ip3d); BOOK_VF(mu_ip3dErr); BOOK_VF(mu_ip3dSig);
  BOOK_VF(mu_minChi2AnyPV);
  BOOK_VF(mu_pfIsoChg03); BOOK_VF(mu_pfIsoNeu03); BOOK_VF(mu_pfIsoPho03); BOOK_VF(mu_pfIsoPU03);
  BOOK_VF(mu_pfRelIso03); BOOK_VF(mu_pfRelIso04); BOOK_VF(mu_trkRelIso);
  BOOK_VI(mu_gen_pdgId); BOOK_VI(mu_gen_momPdgId); BOOK_VI(mu_gen_gmomPdgId);
  BOOK_VF(mu_gen_pt); BOOK_VF(mu_gen_eta); BOOK_VF(mu_gen_phi);
  BOOK_VI(mu_simType); BOOK_VI(mu_simExtType); BOOK_VI(mu_simPdgId); BOOK_VI(mu_simMotherPdgId);
  BOOK_VI(mu_mcCode); BOOK_VI(mu_mcSimpleCode); BOOK_VI(mu_ancestorPdgId);
}

// ------------------------------------------------------ dimuon candidates --
void BMMRootTree::bookDimuonBranches() {
  BOOK_VI(mm_mu1_index); BOOK_VI(mm_mu2_index);
  BOOK_VF(mm_mass); BOOK_VF(mm_pt); BOOK_VF(mm_eta); BOOK_VF(mm_phi);
  BOOK_VI(mm_kin_valid);
  BOOK_VF(mm_kin_mass); BOOK_VF(mm_kin_masserr);
  BOOK_VF(mm_kin_pt); BOOK_VF(mm_kin_eta); BOOK_VF(mm_kin_phi);
  BOOK_VF(mm_kin_vtx_x); BOOK_VF(mm_kin_vtx_y); BOOK_VF(mm_kin_vtx_z);
  BOOK_VF(mm_kin_vtx_xErr); BOOK_VF(mm_kin_vtx_yErr); BOOK_VF(mm_kin_vtx_zErr);
  BOOK_VF(mm_kin_vtx_chi2dof); BOOK_VF(mm_kin_vtx_prob);
  BOOK_VF(mm_kin_lxy); BOOK_VF(mm_kin_lxyErr); BOOK_VF(mm_kin_slxy);
  BOOK_VF(mm_kin_l3d); BOOK_VF(mm_kin_l3dErr); BOOK_VF(mm_kin_sl3d);
  BOOK_VF(mm_kin_alpha); BOOK_VF(mm_kin_alphaErr); BOOK_VF(mm_kin_cosAlpha);
  BOOK_VF(mm_kin_alpha2D); BOOK_VF(mm_kin_cosAlpha2D);
  BOOK_VF(mm_kin_alphaBS); BOOK_VF(mm_kin_cosAlphaBS);
  BOOK_VF(mm_kin_dRflight);
  BOOK_VF(mm_kin_chi2PVSVxy);
  BOOK_VF(mm_kin_ct2D); BOOK_VF(mm_kin_ctErr2D);
  BOOK_VF(mm_kin_ct3D); BOOK_VF(mm_kin_ctErr3D);
  BOOK_VF(mm_kin_ct2D_BS); BOOK_VF(mm_kin_ctErr2D_BS);
  BOOK_VF(mm_kin_ct2D_closestZ); BOOK_VF(mm_kin_ctErr2D_closestZ);
  BOOK_VF(mm_kin_ct2D_alpha); BOOK_VF(mm_kin_ctErr2D_alpha);
  BOOK_VF(mm_kin_ctMPV); BOOK_VF(mm_kin_ctErrMPV);
  BOOK_VF(mm_kin_tau); BOOK_VF(mm_kin_tauErr);
  BOOK_VF(mm_kin_pvip); BOOK_VF(mm_kin_pvipErr); BOOK_VF(mm_kin_spvip);
  BOOK_VI(mm_kin_pv_index); BOOK_VI(mm_kin_pvz_index); BOOK_VI(mm_kin_pvalpha_index);
  BOOK_VI(mm_kin_pv_ntrk);
  BOOK_VF(mm_doca);
  BOOK_VF(mm_dphi); BOOK_VF(mm_deta); BOOK_VF(mm_dr);
  BOOK_VI(mm_cowboy); BOOK_VI(mm_topology);
  BOOK_VF(mm_dphiSigned); BOOK_VF(mm_openingAngle);
  BOOK_VF(mm_ptAsym); BOOK_VF(mm_cosThetaStar);
  BOOK_VF(mm_m1iso); BOOK_VF(mm_m2iso); BOOK_VF(mm_iso05); BOOK_VF(mm_iso07);
  BOOK_VI(mm_closetrk); BOOK_VI(mm_closetrk1); BOOK_VI(mm_closetrk2); BOOK_VI(mm_nTrkClose);
  BOOK_VF(mm_docatrk);
  BOOK_VF(mm_otherVtxMaxProb); BOOK_VF(mm_otherVtxMaxProb1); BOOK_VF(mm_otherVtxMaxProb2);
  BOOK_VF(mm_d0maxSig); BOOK_VF(mm_d0minSig); BOOK_VF(mm_plmin);
  BOOK_VF(mm_mass_kpi); BOOK_VF(mm_mass_pik); BOOK_VF(mm_mass_kk);
  BOOK_VF(mm_mass_pipi); BOOK_VF(mm_mass_pk); BOOK_VF(mm_mass_kp);
  BOOK_VI(mm_gen_pdgId); BOOK_VI(mm_gen_cat); BOOK_VI(mm_gen_match);
  BOOK_VF(mm_gen_mass); BOOK_VF(mm_gen_pt); BOOK_VF(mm_gen_eta);
  BOOK_VF(mm_gen_lxy); BOOK_VF(mm_gen_l3d); BOOK_VF(mm_gen_tau);
}

// ------------------------------------------------------- B+ -> J/psi K+ ----
void BMMRootTree::bookBKmmBranches() {
  BOOK_VI(bkmm_mm_index);
  BOOK_VF(bkmm_kaon_pt); BOOK_VF(bkmm_kaon_eta); BOOK_VF(bkmm_kaon_phi);
  BOOK_VI(bkmm_kaon_charge);
  BOOK_VF(bkmm_kaon_dxySig); BOOK_VF(bkmm_kaon_dzSig); BOOK_VF(bkmm_kaon_normChi2);
  BOOK_VI(bkmm_kaon_nPixHit); BOOK_VI(bkmm_kaon_nTrkLayer); BOOK_VI(bkmm_kaon_isMuon);
  BOOK_VI(bkmm_jpsimc_valid);
  BOOK_VF(bkmm_jpsimc_mass); BOOK_VF(bkmm_jpsimc_masserr);
  BOOK_VF(bkmm_jpsimc_pt); BOOK_VF(bkmm_jpsimc_eta); BOOK_VF(bkmm_jpsimc_phi);
  BOOK_VF(bkmm_jpsimc_vtx_x); BOOK_VF(bkmm_jpsimc_vtx_y); BOOK_VF(bkmm_jpsimc_vtx_z);
  BOOK_VF(bkmm_jpsimc_vtx_chi2dof); BOOK_VF(bkmm_jpsimc_vtx_prob);
  BOOK_VF(bkmm_jpsimc_lxy); BOOK_VF(bkmm_jpsimc_slxy);
  BOOK_VF(bkmm_jpsimc_l3d); BOOK_VF(bkmm_jpsimc_sl3d);
  BOOK_VF(bkmm_jpsimc_alpha); BOOK_VF(bkmm_jpsimc_cosAlpha);
  BOOK_VF(bkmm_jpsimc_ct2D); BOOK_VF(bkmm_jpsimc_ctErr2D); BOOK_VF(bkmm_jpsimc_ct3D);
  BOOK_VF(bkmm_jpsimc_pvip); BOOK_VF(bkmm_jpsimc_spvip);
  BOOK_VF(bkmm_nofit_mass);
  BOOK_VF(bkmm_iso05); BOOK_VF(bkmm_docatrk);
  BOOK_VI(bkmm_closetrk);
  BOOK_VI(bkmm_gen_pdgId); BOOK_VI(bkmm_gen_match);
}

// ------------------------------------------------------ Bs -> J/psi phi ----
void BMMRootTree::bookBKKmmBranches() {
  BOOK_VI(bkkmm_mm_index);
  BOOK_VF(bkkmm_kaon1_pt); BOOK_VF(bkkmm_kaon1_eta); BOOK_VF(bkkmm_kaon1_phi);
  BOOK_VF(bkkmm_kaon2_pt); BOOK_VF(bkkmm_kaon2_eta); BOOK_VF(bkkmm_kaon2_phi);
  BOOK_VI(bkkmm_kaon1_charge); BOOK_VI(bkkmm_kaon2_charge);
  BOOK_VF(bkkmm_phi_mass); BOOK_VF(bkkmm_phi_mass_fit);
  BOOK_VI(bkkmm_jpsimc_valid);
  BOOK_VF(bkkmm_jpsimc_mass); BOOK_VF(bkkmm_jpsimc_masserr);
  BOOK_VF(bkkmm_jpsimc_pt); BOOK_VF(bkkmm_jpsimc_eta); BOOK_VF(bkkmm_jpsimc_phi);
  BOOK_VF(bkkmm_jpsimc_vtx_chi2dof); BOOK_VF(bkkmm_jpsimc_vtx_prob);
  BOOK_VF(bkkmm_jpsimc_lxy); BOOK_VF(bkkmm_jpsimc_slxy);
  BOOK_VF(bkkmm_jpsimc_l3d); BOOK_VF(bkkmm_jpsimc_sl3d);
  BOOK_VF(bkkmm_jpsimc_alpha); BOOK_VF(bkkmm_jpsimc_cosAlpha);
  BOOK_VF(bkkmm_jpsimc_ct2D); BOOK_VF(bkkmm_jpsimc_ctErr2D); BOOK_VF(bkkmm_jpsimc_ct3D);
  BOOK_VF(bkkmm_jpsimc_pvip); BOOK_VF(bkkmm_jpsimc_spvip);
  BOOK_VF(bkkmm_costheta); BOOK_VF(bkkmm_cospsi); BOOK_VF(bkkmm_phiangle);
  BOOK_VI(bkkmm_gen_match);
}

// --------------------------------------------------- two-body hadronic -----
void BMMRootTree::bookHadronicBranches() {
  BOOK_VF(hh_trk1_pt); BOOK_VF(hh_trk1_eta); BOOK_VF(hh_trk1_phi);
  BOOK_VF(hh_trk2_pt); BOOK_VF(hh_trk2_eta); BOOK_VF(hh_trk2_phi);
  BOOK_VI(hh_trk1_charge); BOOK_VI(hh_trk2_charge);
  BOOK_VF(hh_trk1_dxySig); BOOK_VF(hh_trk1_dzSig); BOOK_VF(hh_trk1_normChi2);
  BOOK_VF(hh_trk2_dxySig); BOOK_VF(hh_trk2_dzSig); BOOK_VF(hh_trk2_normChi2);
  BOOK_VI(hh_trk1_nPixHit); BOOK_VI(hh_trk1_nTrkLayer); BOOK_VI(hh_trk1_highPurity);
  BOOK_VI(hh_trk2_nPixHit); BOOK_VI(hh_trk2_nTrkLayer); BOOK_VI(hh_trk2_highPurity);
  BOOK_VI(hh_trk1_muIndex); BOOK_VI(hh_trk2_muIndex);
  BOOK_VF(hh_trk1_muSoftMva); BOOK_VF(hh_trk2_muSoftMva);
  BOOK_VI(hh_valid);
  BOOK_VF(hh_pt); BOOK_VF(hh_eta); BOOK_VF(hh_phi);
  BOOK_VF(hh_vtx_x); BOOK_VF(hh_vtx_y); BOOK_VF(hh_vtx_z);
  BOOK_VF(hh_vtx_chi2dof); BOOK_VF(hh_vtx_prob);
  BOOK_VF(hh_lxy); BOOK_VF(hh_slxy); BOOK_VF(hh_l3d); BOOK_VF(hh_sl3d);
  BOOK_VF(hh_alpha); BOOK_VF(hh_cosAlpha);
  BOOK_VF(hh_ct2D); BOOK_VF(hh_ctErr2D);
  BOOK_VF(hh_doca);
  BOOK_VF(hh_mass_mumu); BOOK_VF(hh_mass_kpi); BOOK_VF(hh_mass_pik);
  BOOK_VF(hh_mass_kk); BOOK_VF(hh_mass_pipi);
  BOOK_VF(hh_mass_pk); BOOK_VF(hh_mass_kp); BOOK_VF(hh_mass_ppi); BOOK_VF(hh_mass_pip);
  BOOK_VF(hh_iso05); BOOK_VF(hh_docatrk);
  BOOK_VI(hh_closetrk);
  BOOK_VI(hh_trk1_gen_pdgId); BOOK_VI(hh_trk2_gen_pdgId);
  BOOK_VI(hh_gen_pdgId); BOOK_VI(hh_gen_cat);
}

// ------------------------------------------------------ generator level ----
void BMMRootTree::bookGenBranches() {
  BOOK_I(gen_n);
  BOOK_I(gen_hasSignal);
  BOOK_I(gen_signal_cat);
  BOOK_VI(gen_pdgId); BOOK_VI(gen_status); BOOK_VI(gen_mother_pdgId); BOOK_VI(gen_nDau);
  BOOK_VF(gen_pt); BOOK_VF(gen_eta); BOOK_VF(gen_phi); BOOK_VF(gen_mass);
  BOOK_VF(gen_prod_x); BOOK_VF(gen_prod_y); BOOK_VF(gen_prod_z);
  BOOK_VF(gen_vtx_x); BOOK_VF(gen_vtx_y); BOOK_VF(gen_vtx_z);
  BOOK_VF(gen_lxy); BOOK_VF(gen_l3d); BOOK_VF(gen_ct2D); BOOK_VF(gen_ct3D); BOOK_VF(gen_tau);
  BOOK_VI(gen_cat);
  BOOK_VI(gen_dau1_pdgId); BOOK_VI(gen_dau2_pdgId);
  BOOK_VI(gen_dau3_pdgId); BOOK_VI(gen_dau4_pdgId);
  BOOK_VI(gen_isMixed); BOOK_VI(gen_iniFlavour); BOOK_VI(gen_endFlavour);
  BOOK_VF(gen_mup_pt); BOOK_VF(gen_mup_eta); BOOK_VF(gen_mup_phi);
  BOOK_VF(gen_mum_pt); BOOK_VF(gen_mum_eta); BOOK_VF(gen_mum_phi);
  BOOK_VI(gen_inAcc);
}

// ----------------------------------------------------------------------- --
void BMMRootTree::resetEntries() {
  for (auto* v : fvecs_) v->clear();
  for (auto* v : ivecs_) v->clear();
  for (auto* s : fscalars_) *s = kNoValF;
  for (auto* s : iscalars_) *s = kNoValI;
  for (int i = 0; i < 9; ++i) PVcovariance[i] = kNoValF;

  event = 0;

  for (auto& kv : hltBit_)      kv.second = kNoValI;
  for (auto& kv : hltPrescale_) kv.second = kNoValF;
  for (auto& kv : hltMuMatch_)  kv.second.clear();
}

void BMMRootTree::fill() {
  if (bmmTree_) bmmTree_->Fill();
}

void BMMRootTree::fillRunTree() {
  if (runTree_) runTree_->Fill();
}

void BMMRootTree::writeFile() {
  if (!bmmFile_) return;
  bmmFile_->cd();
  bmmFile_->Write();
  bmmFile_->Close();
  bmmFile_ = nullptr;
  bmmTree_ = nullptr;
  runTree_ = nullptr;
}

#undef BOOK_I
#undef BOOK_F
#undef BOOK_VF
#undef BOOK_VI
