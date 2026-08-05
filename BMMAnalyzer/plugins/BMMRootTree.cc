#include "RareDiMuon/BMMAnalyzer/interface/BMMRootTree.h"

BMMRootTree::BMMRootTree()
	{
		resetEntries();
		bmmTree_ = 0;
		bmmFile_ = 0;
	}

void BMMRootTree::createTree(const std::string filename)
{
  // open root file
  bmmFile_ = new TFile (filename.c_str(), "RECREATE" );
  int bufsize = 256000;
  // create tree structure
  bmmTree_ = new TTree("BMMTree","BMMTree",bufsize);



  trigMatch_DoubleMu4_3_Bs_ = new std::vector<int>(); 
	trigMatch_DoubleMu4_3_LowMass_ = new std::vector<int>(); 
	trigMatch_DoubleMu4_LowMass_Displaced_ = new std::vector<int>(); 
	trigMatch_DoubleMu4_3_Photon4_BsToMMG_ = new std::vector<int>();
	trigMatch_DoubleMu4_3_Displaced_Photon4_BsToMMG_ = new std::vector<int>(); 
	trigMatch_DoubleMu4_JpsiTrkTrk_Displaced_ = new std::vector<int>(); 
	trigMatch_DoubleMu4_Jpsi_NoVertexing_ = new std::vector<int>();
	trigMatch_DoubleMu4_Jpsi_Displaced_ = new std::vector<int>();


  bmmTree_->Branch("runNumber",&runNumber_ ,"runNumber/I");
  bmmTree_->Branch("eventNumber",&eventNumber_,"eventNumber/i");
  bmmTree_->Branch("lumiSection",&lumiSection_,"lumiSection/I");
  bmmTree_->Branch("GenXsec",&GenXsec_,"GenXsec/D");
  bmmTree_->Branch("GenXsecErr",&GenXsecErr_,"GenXsecErr/D");
  bmmTree_->Branch("FilterEff",&FilterEff_,"FilterEff/D");
  bmmTree_->Branch("FilterEffErr",&FilterEffErr_,"FilterEffErr/D");
  bmmTree_->Branch("nEvents",&nEvents_,"nEvents/I");
  bmmTree_->Branch("LumiEquivalent",&LumiEquivalent_,"LumiEquivalent/D");
  bmmTree_->Branch("LumiEquivalentErr",&LumiEquivalentErr_,"LumiEquivalentErr/D");

 
	
  bmmTree_->Branch("PUinteraction",&PUinteraction_,"PUinteraction/I");
  bmmTree_->Branch("PUTrueinteraction",&PUTrueinteraction_,"PUTrueinteraction/I");
  bmmTree_->Branch("isPV",&isPV_,"isPV/I");
  bmmTree_->Branch("NTracksPVbeforecut",&NTracksPVbeforecut_,"NTracksPVbeforecut/I");
  bmmTree_->Branch("NVerticesbeforecut",&NVerticesbeforecut_,"NVerticesbeforecut/I");
  bmmTree_->Branch("NVerticesaftercut",&NVerticesaftercut_,"NVerticesaftercut/I");
  bmmTree_->Branch("PVx",&PVx_,"PVx/D");
  bmmTree_->Branch("PVy",&PVy_,"PVy/D");
  bmmTree_->Branch("PVz",&PVz_,"PVz/D");
  bmmTree_->Branch("PVerrx",&PVerrx_,"PVerrx/D");
  bmmTree_->Branch("PVerry",&PVerry_,"PVerry/D");
  bmmTree_->Branch("PVerrz",&PVerrz_,"PVerrz/D");
  bmmTree_->Branch("PVcovariance",&PVcovariance_, "PVcovariance[9]/D");
  bmmTree_->Branch("PVndof",&PVndof_,"PVndof/D");
  bmmTree_->Branch("PVrho",&PVrho_,"PVrho/D");
  bmmTree_->Branch("isBS",&isBS_,"isBS/I");
  bmmTree_->Branch("BSx",&BSx_,"BSx/D");
  bmmTree_->Branch("BSy",&BSy_,"BSy/D");
  bmmTree_->Branch("BSsigmaZ",&BSsigmaZ_,"BSsigmaZ/D");
  bmmTree_->Branch("BSdsigmaZ",&BSdsigmaZ_,"BSdsigmaZ/D");
  bmmTree_->Branch("dedxTrk",&dedxTrk_,"dedxTrk/D");
  bmmTree_->Branch("errdedxTrk",&errdedxTrk_,"errdedxTrk/D");
  bmmTree_->Branch("numdedxTrk",&numdedxTrk_,"numdedxTrk/I");
  bmmTree_->Branch("triggerbit_HLT_DoubleMu4_LowMass_Displaced", &triggerbit_HLT_DoubleMu4_LowMass_Displaced_,"triggerbit_HLT_DoubleMu4_LowMass_Displaced/I");
  bmmTree_->Branch("triggerbit_HLT_DoubleMu4_LowMass", &triggerbit_HLT_DoubleMu4_LowMass_,"triggerbit_HLT_DoubleMu4_LowMass/I");
  bmmTree_->Branch("triggerbit_HLT_DoubleMu4_3_Bs", &triggerbit_HLT_DoubleMu4_3_Bs_,"triggerbit_HLT_DoubleMu4_3_Bs/I");
  bmmTree_->Branch("triggerbit_HLT_DoubleMu4_3_Photon4_BsToMMG", &triggerbit_HLT_DoubleMu4_3_Photon4_BsToMMG_,"triggerbit_HLT_DoubleMu4_3_Photon4_BsToMMG/I");
  bmmTree_->Branch("triggerbit_HLT_DoubleMu4_3_Displaced_Photon4_BsToMMG", &triggerbit_HLT_DoubleMu4_3_Displaced_Photon4_BsToMMG_,"triggerbit_HLT_DoubleMu4_3_Displaced_Photon4_BsToMMG/I");
  bmmTree_->Branch("triggerbit_HLTDimuon4JpsiDisplaced", &triggerbit_HLTDimuon4JpsiDisplaced_,"triggerbit_HLTDimuon4JpsiDisplaced_/I");
  bmmTree_->Branch("triggerbit_HLTDimuon4JpsiNoVertexing",&triggerbit_HLTDimuon4JpsiNoVertexing_,"triggerbit_HLTDimuon4JpsiNoVertexing_/I");
  bmmTree_->Branch("triggerbit_HLTDimuon4JpsiTrkTrkDisplaced",&triggerbit_HLTDimuon4JpsiTrkTrkDisplaced_,"triggerbit_HLTDimuon4JpsiTrkTrkDisplaced_/I");
  bmmTree_->Branch("trigMatch_DoubleMu4_3_Bs", "vector<int>", trigMatch_DoubleMu4_3_Bs_); 
  bmmTree_->Branch("trigMatch_DoubleMu4_3_LowMass", "vector<int>", trigMatch_DoubleMu4_3_LowMass_); 
  bmmTree_->Branch("trigMatch_DoubleMu4_LowMass_Displaced", "vector<int>", trigMatch_DoubleMu4_LowMass_Displaced_); 
  bmmTree_->Branch("trigMatch_DoubleMu4_3_Photon4_BsToMMG", "vector<int>", trigMatch_DoubleMu4_3_Photon4_BsToMMG_);
  bmmTree_->Branch("trigMatch_DoubleMu4_3_Displaced_Photon4_BsToMMG","vector<int>", trigMatch_DoubleMu4_3_Displaced_Photon4_BsToMMG_); 
  bmmTree_->Branch("trigMatch_DoubleMu4_JpsiTrkTrk_Displaced", "vector<int>", trigMatch_DoubleMu4_JpsiTrkTrk_Displaced_);
  bmmTree_->Branch("trigMatch_DoubleMu4_Jpsi_NoVertexing", "vector<int>", trigMatch_DoubleMu4_Jpsi_NoVertexing_);
  bmmTree_->Branch("trigMatch_DoubleMu4_Jpsi_Displaced", "vector<int>", trigMatch_DoubleMu4_Jpsi_Displaced_);


  bmmTree_->Branch("CosDeltaAlpha", &CosDeltaAlpha_, "CosDeltaAlpha/D");
bmmTree_->Branch("MuMuDCA", &MuMuDCA_, "MuMuDCA/D");
bmmTree_->Branch("MuMuDistance", &MuMuDistance_, "MuMuDistance/D");
bmmTree_->Branch("MuMuDistanceSigma", &MuMuDistanceSigma_, "MuMuDistanceSigma/D");
bmmTree_->Branch("MuDr1", &MuDr1_, "MuDr1/D");
bmmTree_->Branch("MuDr2", &MuDr2_, "MuDr2/D");
bmmTree_->Branch("BdCosDeltaAlpha", &BdCosDeltaAlpha_, "BdCosDeltaAlpha/D");
bmmTree_->Branch("BdMuMuDCA", &BdMuMuDCA_, "BdMuMuDCA/D");
bmmTree_->Branch("BdMuMuDistance", &BdMuMuDistance_, "BdMuMuDistance/D");
bmmTree_->Branch("BdMuMuDistanceSigma", &BdMuMuDistanceSigma_, "BdMuMuDistanceSigma/D");
bmmTree_->Branch("BdMuDr1", &BdMuDr1_, "BdMuDr1/D");
bmmTree_->Branch("BdMuDr2", &BdMuDr2_, "BdMuDr2/D");
bmmTree_->Branch("MuonCat1", &MuonCat1_, "MuonCat1/I");
bmmTree_->Branch("MuonCat2", &MuonCat2_, "MuonCat2/I");
bmmTree_->Branch("Mu1GlobalMuonPromptTight", &Mu1GlobalMuonPromptTight_, "Mu1GlobalMuonPromptTight/I");
bmmTree_->Branch("Mu2GlobalMuonPromptTight", &Mu2GlobalMuonPromptTight_, "Mu2GlobalMuonPromptTight/I");
bmmTree_->Branch("Mu1TrackerMuonArbitrated", &Mu1TrackerMuonArbitrated_, "Mu1TrackerMuonArbitrated/I");
bmmTree_->Branch("Mu1TMLastStationTight", &Mu1TMLastStationTight_, "Mu1TMLastStationTight/I");
bmmTree_->Branch("Mu1TMOneStationTight", &Mu1TMOneStationTight_, "Mu1TMOneStationTight/I");
bmmTree_->Branch("Mu1TMLastStationOptimizedLowPtTight", &Mu1TMLastStationOptimizedLowPtTight_, "Mu1TMLastStationOptimizedLowPtTight/I");
bmmTree_->Branch("Mu1TMLastStationAngTight", &Mu1TMLastStationAngTight_, "Mu1TMLastStationAngTight/I");
bmmTree_->Branch("Mu1TMOneStationAngTight", &Mu1TMOneStationAngTight_, "Mu1TMOneStationAngTight/I");
bmmTree_->Branch("Mu1TMLastStationOptimizedBarrelLowPtTight", &Mu1TMLastStationOptimizedBarrelLowPtTight_, "Mu1TMLastStationOptimizedBarrelLowPtTight/I");
bmmTree_->Branch("Mu2TrackerMuonArbitrated", &Mu2TrackerMuonArbitrated_, "Mu2TrackerMuonArbitrated/I");
bmmTree_->Branch("Mu2TMLastStationTight", &Mu2TMLastStationTight_, "Mu2TMLastStationTight/I");
bmmTree_->Branch("Mu2TMOneStationTight", &Mu2TMOneStationTight_, "Mu2TMOneStationTight/I");
bmmTree_->Branch("Mu2TMLastStationOptimizedLowPtTight", &Mu2TMLastStationOptimizedLowPtTight_, "Mu2TMLastStationOptimizedLowPtTight/I");
bmmTree_->Branch("Mu2TMLastStationAngTight", &Mu2TMLastStationAngTight_, "Mu2TMLastStationAngTight/I");
bmmTree_->Branch("Mu2TMOneStationAngTight", &Mu2TMOneStationAngTight_, "Mu2TMOneStationAngTight/I");
bmmTree_->Branch("Mu2TMLastStationOptimizedBarrelLowPtTight", &Mu2TMLastStationOptimizedBarrelLowPtTight_, "Mu2TMLastStationOptimizedBarrelLowPtTight/I");
bmmTree_->Branch("Mu1SoftID", &Mu1SoftID_, "Mu1SoftID/I");
bmmTree_->Branch("Mu2SoftID", &Mu2SoftID_, "Mu2SoftID/I");
bmmTree_->Branch("Mu1Pt_beffit", &Mu1Pt_beffit_, "Mu1Pt_beffit/D");
bmmTree_->Branch("Mu1Pz_beffit", &Mu1Pz_beffit_, "Mu1Pz_beffit/D");
bmmTree_->Branch("Mu1Eta_beffit", &Mu1Eta_beffit_, "Mu1Eta_beffit/D");
bmmTree_->Branch("Mu1Phi_beffit", &Mu1Phi_beffit_, "Mu1Phi_beffit/D");
bmmTree_->Branch("Mu2Pt_beffit", &Mu2Pt_beffit_, "Mu2Pt_beffit/D");
bmmTree_->Branch("Mu2Pz_beffit", &Mu2Pz_beffit_, "Mu2Pz_beffit/D");
bmmTree_->Branch("Mu2Eta_beffit", &Mu2Eta_beffit_, "Mu2Eta_beffit/D");
bmmTree_->Branch("Mu2Phi_beffit", &Mu2Phi_beffit_, "Mu2Phi_beffit/D");
bmmTree_->Branch("BdMu1Pt_beffit", &BdMu1Pt_beffit_, "BdMu1Pt_beffit/D");
bmmTree_->Branch("BdMu1Pz_beffit", &BdMu1Pz_beffit_, "BdMu1Pz_beffit/D");
bmmTree_->Branch("BdMu1Eta_beffit", &BdMu1Eta_beffit_, "BdMu1Eta_beffit/D");
bmmTree_->Branch("BdMu1Phi_beffit", &BdMu1Phi_beffit_, "BdMu1Phi_beffit/D");
bmmTree_->Branch("BdMu2Pt_beffit", &BdMu2Pt_beffit_, "BdMu2Pt_beffit/D");
bmmTree_->Branch("BdMu2Pz_beffit", &BdMu2Pz_beffit_, "BdMu2Pz_beffit/D");
bmmTree_->Branch("BdMu2Eta_beffit", &BdMu2Eta_beffit_, "BdMu2Eta_beffit/D");
bmmTree_->Branch("BdMu2Phi_beffit", &BdMu2Phi_beffit_, "BdMu2Phi_beffit/D");
bmmTree_->Branch("BdM_nofit", &BdM_nofit_, "BdM_nofit/D");
bmmTree_->Branch("BdPhi_nofit", &BdPhi_nofit_, "BdPhi_nofit/D");
bmmTree_->Branch("BdEta_nofit", &BdEta_nofit_, "BdEta_nofit/D");
bmmTree_->Branch("BdPt_nofit", &BdPt_nofit_, "BdPt_nofit/D");
bmmTree_->Branch("BdPz_nofit", &BdPz_nofit_, "BdPz_nofit/D");
bmmTree_->Branch("Mu1Chi2", &Mu1Chi2_, "Mu1Chi2/D");
bmmTree_->Branch("Mu1nHits", &Mu1nHits_, "Mu1nHits/I");
bmmTree_->Branch("Mu2Chi2", &Mu2Chi2_, "Mu2Chi2/D");
bmmTree_->Branch("Mu2nHits", &Mu2nHits_, "Mu2nHits/I");
bmmTree_->Branch("Mu1pixH", &Mu1pixH_, "Mu1pixH/I");
bmmTree_->Branch("Mu1trkH", &Mu1trkH_, "Mu1trkH/I");
bmmTree_->Branch("Mu2pixH", &Mu2pixH_, "Mu2pixH/I");
bmmTree_->Branch("Mu2trkH", &Mu2trkH_, "Mu2trkH/I");
bmmTree_->Branch("Mu1d0", &Mu1d0_, "Mu1d0/D");
bmmTree_->Branch("Mu2d0", &Mu2d0_, "Mu2d0/D");
bmmTree_->Branch("Mu1dz", &Mu1dz_, "Mu1dz/D");
bmmTree_->Branch("Mu2dz", &Mu2dz_, "Mu2dz/D");
bmmTree_->Branch("BdLxy", &BdLxy_, "BdLxy/D");
bmmTree_->Branch("BdLxyErr", &BdLxyErr_, "BdLxyErr/D");
bmmTree_->Branch("BdCt", &BdCt_, "BdCt/D");
bmmTree_->Branch("BdCt3D", &BdCt3D_, "BdCt3D/D");
bmmTree_->Branch("BdCt2D", &BdCt2D_, "BdCt2D/D");
bmmTree_->Branch("BdCt2DBS", &BdCt2DBS_, "BdCt2DBS/D");
bmmTree_->Branch("BdCt2DMC", &BdCt2DMC_, "BdCt2DMC/D");
bmmTree_->Branch("BdCt3DMC", &BdCt3DMC_, "BdCt3DMC/D");
bmmTree_->Branch("BdCtMPV", &BdCtMPV_, "BdCtMPV/D");
bmmTree_->Branch("BdCt3Drefit", &BdCt3Drefit_, "BdCt3Drefit/D");
bmmTree_->Branch("BdCt2Drefit", &BdCt2Drefit_, "BdCt2Drefit/D");
bmmTree_->Branch("BdCtMPVrefit", &BdCtMPVrefit_, "BdCtMPVrefit/D");
bmmTree_->Branch("BdCtErr", &BdCtErr_, "BdCtErr/D");
bmmTree_->Branch("BdCtErr3D", &BdCtErr3D_, "BdCtErr3D/D");
bmmTree_->Branch("BdCtErr2D", &BdCtErr2D_, "BdCtErr2D/D");
bmmTree_->Branch("BdCtErr2DBS", &BdCtErr2DBS_, "BdCtErr2DBS/D");
bmmTree_->Branch("BdCtErr2DClosestZ", &BdCtErr2DClosestZ_, "BdCtErr2DClosestZ/D");
bmmTree_->Branch("BdCtErr2D2", &BdCtErr2D2_, "BdCtErr2D2/D");
bmmTree_->Branch("BdCtErrMPV", &BdCtErrMPV_, "BdCtErrMPV/D");
bmmTree_->Branch("BdCtErr3Drefit", &BdCtErr3Drefit_, "BdCtErr3Drefit/D");
bmmTree_->Branch("BdCtErr2Drefit", &BdCtErr2Drefit_, "BdCtErr2Drefit/D");
bmmTree_->Branch("BdCtErrMPVrefit", &BdCtErrMPVrefit_, "BdCtErrMPVrefit/D");
bmmTree_->Branch("BdCtErr2DBSOld", &BdCtErr2DBSOld_, "BdCtErr2DBSOld/D");
bmmTree_->Branch("BdCt2DBSOld", &BdCt2DBSOld_, "BdCt2DBSOld/D");
bmmTree_->Branch("BdCtErr2DClosestZOld", &BdCtErr2DClosestZOld_, "BdCtErr2DClosestZOld/D");
bmmTree_->Branch("BdCt2DPVClosestZOld", &BdCt2DPVClosestZOld_, "BdCt2DPVClosestZOld/D");
bmmTree_->Branch("BdCtErr2DOld", &BdCtErr2DOld_, "BdCtErr2DOld/D");
bmmTree_->Branch("BdCt2DOld", &BdCt2DOld_, "BdCt2DOld/D");

bmmTree_->Branch("TrackMultiplicity", &TrackMultiplicity_, "TrackMultiplicity/I");
bmmTree_->Branch("TrackMultiplicityBp", &TrackMultiplicityBp_, "TrackMultiplicityBp/I");
bmmTree_->Branch("TrackMultiplicityBd", &TrackMultiplicityBd_, "TrackMultiplicityBd/I");
bmmTree_->Branch("MuonMultiplicity", &MuonMultiplicity_, "MuonMultiplicity/I");
bmmTree_->Branch("ElectronMultiplicity", &ElectronMultiplicity_, "ElectronMultiplicity/I");



}

BMMRootTree::~BMMRootTree()
{}

void BMMRootTree::writeFile()
{
  bmmFile_->Write();
  bmmFile_->Close();

}
void BMMRootTree::resetEntries()
{
	
	runNumber_          = -9999999;
	eventNumber_        = -9999999;
	lumiSection_        = -9999999;
  GenXsec_              = -9999999;
  GenXsecErr_           = -9999999;
  FilterEff_           = -9999999;
  FilterEffErr_         = -9999999;
  nEvents_              = -9999999;
  LumiEquivalent_       = -9999999;
  LumiEquivalentErr_    = -9999999;

  PUinteraction_      = -9999999;
	PUTrueinteraction_  = -9999999;
	NVerticesbeforecut_ = -9999999;
	NVerticesaftercut_  = -9999999;
	NTracksPVbeforecut_ = -9999999;
	BSx_                = -9999999;
	BSy_                = -9999999;
	BSz_                = -9999999;
	BSdx_               = -9999999;
  BSdy_               = -9999999;
	BSdz_               = -9999999;
	BSdxdz_             = -9999999;
	BSdydz_             = -9999999;
	BSsigmaZ_           = -9999999;
	BSdsigmaZ_          = -9999999;
	PVx_                = -9999999;
	PVy_                = -9999999;
	PVz_                = -9999999;
	PVerrx_             = -9999999;
	PVerry_             = -9999999;
	PVerrz_             = -9999999;
	PVndof_             = -9999999;
	PVrho_              = -9999999;
 
  isBS_               = -9999999;
	isPV_               = -9999999;
	dedxTrk_            = -9999999;
	errdedxTrk_         = -9999999;
	numdedxTrk_         = -9999999;
	triggerbit_HLT_DoubleMu4_LowMass_Displaced_            = -9999999;
	triggerbit_HLT_DoubleMu4_3_Bs_                         = -9999999;
	triggerbit_HLT_DoubleMu4_LowMass_                      = -9999999;
	triggerbit_HLT_DoubleMu4_3_Photon4_BsToMMG_            = -9999999;
	triggerbit_HLT_DoubleMu4_3_Displaced_Photon4_BsToMMG_  = -9999999;
	triggerbit_HLTDimuon4JpsiDisplaced_                    = -9999999;
	triggerbit_HLTDimuon4JpsiNoVertexing_                  = -9999999;
	triggerbit_HLTDimuon4JpsiTrkTrkDisplaced_              = -9999999;



  CosDeltaAlpha_          = -9999999;
MuMuDCA_                = -9999999;
MuMuDistance_           = -9999999;
MuMuDistanceSigma_      = -9999999;
MuDr1_                  = -9999999;
MuDr2_                  = -9999999;
BdCosDeltaAlpha_        = -9999999;
BdMuMuDCA_              = -9999999;
BdMuMuDistance_         = -9999999;
BdMuMuDistanceSigma_    = -9999999;
BdMuDr1_                = -9999999;
BdMuDr2_                = -9999999;
MuonCat1_               = -9999999;
MuonCat2_               = -9999999;
Mu1GlobalMuonPromptTight_ = -9999999;
Mu2GlobalMuonPromptTight_ = -9999999;
Mu1TrackerMuonArbitrated_ = -9999999;
Mu1TMLastStationTight_  = -9999999;
Mu1TMOneStationTight_   = -9999999;
Mu1TMLastStationOptimizedLowPtTight_ = -9999999;
Mu1TMLastStationAngTight_ = -9999999;
Mu1TMOneStationAngTight_ = -9999999;
Mu1TMLastStationOptimizedBarrelLowPtTight_ = -9999999;
Mu2TrackerMuonArbitrated_ = -9999999;
Mu2TMLastStationTight_  = -9999999;
Mu2TMOneStationTight_   = -9999999;
Mu2TMLastStationOptimizedLowPtTight_ = -9999999;
Mu2TMLastStationAngTight_ = -9999999;
Mu2TMOneStationAngTight_ = -9999999;
Mu2TMLastStationOptimizedBarrelLowPtTight_ = -9999999;
Mu1SoftID_              = -9999999;
Mu2SoftID_              = -9999999;
Mu1Pt_beffit_           = -9999999;
Mu1Pz_beffit_           = -9999999;
Mu1Eta_beffit_          = -9999999;
Mu1Phi_beffit_          = -9999999;
Mu2Pt_beffit_           = -9999999;
Mu2Pz_beffit_           = -9999999;
Mu2Eta_beffit_          = -9999999;
Mu2Phi_beffit_          = -9999999;
BdMu1Pt_beffit_         = -9999999;
BdMu1Pz_beffit_         = -9999999;
BdMu1Eta_beffit_        = -9999999;
BdMu1Phi_beffit_        = -9999999;
BdMu2Pt_beffit_         = -9999999;
BdMu2Pz_beffit_         = -9999999;
BdMu2Eta_beffit_        = -9999999;
BdMu2Phi_beffit_        = -9999999;
BdM_nofit_              = -9999999;
BdPhi_nofit_            = -9999999;
BdEta_nofit_            = -9999999;
BdPt_nofit_             = -9999999;
BdPz_nofit_             = -9999999;
Mu1Chi2_                = -9999999;
Mu1nHits_               = -9999999;
Mu2Chi2_                = -9999999;
Mu2nHits_               = -9999999;
Mu1pixH_                = -9999999;
Mu1trkH_                = -9999999;
Mu2pixH_                = -9999999;
Mu2trkH_                = -9999999;
Mu1d0_                  = -9999999;
Mu2d0_                  = -9999999;
Mu1dz_                  = -9999999;
Mu2dz_                  = -9999999;
BdLxy_                  = -9999999;
BdLxyErr_               = -9999999;
BdCt_                   = -9999999;
BdCt3D_                 = -9999999;
BdCt2D_                 = -9999999;
BdCt2DBS_               = -9999999;
BdCt2DMC_               = -9999999;
BdCt3DMC_               = -9999999;
BdCtMPV_                = -9999999;
BdCt3Drefit_            = -9999999;
BdCt2Drefit_            = -9999999;
BdCtMPVrefit_           = -9999999;
BdCtErr_                = -9999999;
BdCtErr3D_              = -9999999;
BdCtErr2D_              = -9999999;
BdCtErr2DBS_            = -9999999;
BdCtErr2DClosestZ_      = -9999999;
BdCtErr2D2_             = -9999999;
BdCtErrMPV_             = -9999999;
BdCtErr3Drefit_         = -9999999;
BdCtErr2Drefit_         = -9999999;
BdCtErrMPVrefit_        = -9999999;
BdCtErr2DBSOld_         = -9999999;
BdCt2DBSOld_            = -9999999;
BdCtErr2DClosestZOld_   = -9999999;
BdCt2DPVClosestZOld_    = -9999999;
BdCtErr2DOld_           = -9999999;
BdCt2DOld_              = -9999999;

TrackMultiplicity_      = -9999999;
TrackMultiplicityBp_    = -9999999;
TrackMultiplicityBd_    = -9999999;
MuonMultiplicity_       = -9999999;
ElectronMultiplicity_   = -9999999;

}

void BMMRootTree::getDeDx(const double f1, const double f2, const int f3)
{
  dedxTrk_ = f1;
  errdedxTrk_ = f2;
  numdedxTrk_ = f3;
}

void BMMRootTree::getVtx(const double aa, const double bb, const double cc, const double dd, const double ee, const double ff,
                                 const double gg, const double hh, const double ii)
{
  BSx_ = aa;
  BSy_ = bb;
  BSz_ = cc;
  PVx_ = dd;
  PVy_ = ee;
  PVz_ = ff;
  PVerrx_ = gg;
  PVerry_ = hh;
  PVerrz_ = ii;
}

void BMMRootTree::getAngles(const double aa, const double bb, const double cc, const double dd)
{
  costheta_ = aa;
  phi_ = bb;
  cospsi_ = cc;
  AngleB0DecayLength_ = dd;
}

void BMMRootTree::fill()
{
  bmmTree_->Fill();
}
void BMMRootTree::readTree(const std::string filename)
{
  bmmFile_ = new TFile (filename.c_str(), "READ" );
  bmmTree_ =  (TTree*) bmmFile_->Get("BMMTree");
  setBranchAddresses();
}

void BMMRootTree::readTree(std::vector<std::string> filenames){
  TChain * myChain = new TChain("BMMTree");
  for(std::vector<std::string>::iterator it = filenames.begin(); it != filenames.end(); it++){
    myChain->Add( (*it).c_str());
  }
  bmmTree_ = myChain;
  setBranchAddresses();
}
void BMMRootTree::setBranchAddresses(){

  bmmTree_->SetBranchAddress("runNumber", &runNumber_);
  bmmTree_->SetBranchAddress("eventNumber", &eventNumber_);
  bmmTree_->SetBranchAddress("lumiSection", &lumiSection_ );
  bmmTree_->SetBranchAddress("GenXsec", &GenXsec_);
  bmmTree_->SetBranchAddress("GenXsecErr", &GenXsecErr_);
  bmmTree_->SetBranchAddress("FilterEff", &FilterEff_);
  bmmTree_->SetBranchAddress("FilterEffErr", &FilterEffErr_);
  bmmTree_->SetBranchAddress("nEvents", &nEvents_);
  bmmTree_->SetBranchAddress("LumiEquivalent", &LumiEquivalent_);
  bmmTree_->SetBranchAddress("LumiEquivalentErr", &LumiEquivalentErr_);


  
  bmmTree_->SetBranchAddress("PUinteraction", &PUinteraction_);
  bmmTree_->SetBranchAddress("PUTrueinteraction", &PUTrueinteraction_);
  bmmTree_->SetBranchAddress("NVerticesbeforecut",&NVerticesbeforecut_);
  bmmTree_->SetBranchAddress("NVerticesaftercut",&NVerticesaftercut_);
  bmmTree_->SetBranchAddress("NTracksPVbeforecut",&NTracksPVbeforecut_);
  bmmTree_->SetBranchAddress("BSx" , &BSx_ );
  bmmTree_->SetBranchAddress("BSy" , &BSy_ );
  bmmTree_->SetBranchAddress("BSz", &BSz_ );
  bmmTree_->SetBranchAddress("BSdx", &BSdx_ );
  bmmTree_->SetBranchAddress("BSdy"  , &BSdy_ );
  bmmTree_->SetBranchAddress("BSdz" , &BSdz_ );
  bmmTree_->SetBranchAddress("BSdxdz",&BSdxdz_);
  bmmTree_->SetBranchAddress("BSdydz",&BSdydz_);
  bmmTree_->SetBranchAddress("BSsigmaZ",&BSsigmaZ_);
  bmmTree_->SetBranchAddress("BSdsigmaZ",&BSdsigmaZ_);

  bmmTree_->SetBranchAddress("PVx", &PVx_);
  bmmTree_->SetBranchAddress("PVy" , &PVy_);
  bmmTree_->SetBranchAddress("PVz", &PVz_);
  bmmTree_->SetBranchAddress("PVerrx", &PVerrx_);
  bmmTree_->SetBranchAddress("PVerry", &PVerry_);
  bmmTree_->SetBranchAddress("PVerrz", &PVerrz_);
  bmmTree_->SetBranchAddress("PVrho", &PVrho_);
  bmmTree_->SetBranchAddress("PVndof", &PVndof_);
  bmmTree_->SetBranchAddress("PVcovariance", &PVcovariance_);
  bmmTree_->SetBranchAddress("isPV", &isPV_);
  bmmTree_->SetBranchAddress("isBS" , &isBS_);
  bmmTree_->SetBranchAddress("dedxTrk", &dedxTrk_);
  bmmTree_->SetBranchAddress("errdedxTrk", &errdedxTrk_);
  bmmTree_->SetBranchAddress("numdedxTrk", &numdedxTrk_);
  bmmTree_->SetBranchAddress("costheta", &costheta_);
  bmmTree_->SetBranchAddress("triggerbit_HLT_DoubleMu4_LowMass_Displaced", &triggerbit_HLT_DoubleMu4_LowMass_Displaced_);
  bmmTree_->SetBranchAddress("triggerbit_HLT_DoubleMu4_LowMass", &triggerbit_HLT_DoubleMu4_LowMass_);
  bmmTree_->SetBranchAddress("triggerbit_HLT_DoubleMu4_3_Bs", &triggerbit_HLT_DoubleMu4_3_Bs_);
  bmmTree_->SetBranchAddress("triggerbit_HLT_DoubleMu4_3_Photon4_BsToMMG", &triggerbit_HLT_DoubleMu4_3_Photon4_BsToMMG_);
  bmmTree_->SetBranchAddress("triggerbit_HLT_DoubleMu4_3_Displaced_Photon4_BsToMMG", &triggerbit_HLT_DoubleMu4_3_Displaced_Photon4_BsToMMG_);
  bmmTree_->SetBranchAddress("triggerbit_HLTDimuon4JpsiDisplaced",&triggerbit_HLTDimuon4JpsiDisplaced_);
  bmmTree_->SetBranchAddress("triggerbit_HLTDimuon4JpsiNoVertexing",&triggerbit_HLTDimuon4JpsiNoVertexing_);
  bmmTree_->SetBranchAddress("triggerbit_HLTDimuon4JpsiTrkTrkDisplaced_",&triggerbit_HLTDimuon4JpsiTrkTrkDisplaced_);


  bmmTree_->SetBranchAddress("CosDeltaAlpha", &CosDeltaAlpha_);
bmmTree_->SetBranchAddress("MuMuDCA", &MuMuDCA_);
bmmTree_->SetBranchAddress("MuMuDistance", &MuMuDistance_);
bmmTree_->SetBranchAddress("MuMuDistanceSigma", &MuMuDistanceSigma_);
bmmTree_->SetBranchAddress("MuDr1", &MuDr1_);
bmmTree_->SetBranchAddress("MuDr2", &MuDr2_);
bmmTree_->SetBranchAddress("BdCosDeltaAlpha", &BdCosDeltaAlpha_);
bmmTree_->SetBranchAddress("BdMuMuDCA", &BdMuMuDCA_);
bmmTree_->SetBranchAddress("BdMuMuDistance", &BdMuMuDistance_);
bmmTree_->SetBranchAddress("BdMuMuDistanceSigma", &BdMuMuDistanceSigma_);
bmmTree_->SetBranchAddress("BdMuDr1", &BdMuDr1_);
bmmTree_->SetBranchAddress("BdMuDr2", &BdMuDr2_);
bmmTree_->SetBranchAddress("MuonCat1", &MuonCat1_);
bmmTree_->SetBranchAddress("MuonCat2", &MuonCat2_);
bmmTree_->SetBranchAddress("Mu1GlobalMuonPromptTight", &Mu1GlobalMuonPromptTight_);
bmmTree_->SetBranchAddress("Mu2GlobalMuonPromptTight", &Mu2GlobalMuonPromptTight_);
bmmTree_->SetBranchAddress("Mu1TrackerMuonArbitrated", &Mu1TrackerMuonArbitrated_);
bmmTree_->SetBranchAddress("Mu1TMLastStationTight", &Mu1TMLastStationTight_);
bmmTree_->SetBranchAddress("Mu1TMOneStationTight", &Mu1TMOneStationTight_);
bmmTree_->SetBranchAddress("Mu1TMLastStationOptimizedLowPtTight", &Mu1TMLastStationOptimizedLowPtTight_);
bmmTree_->SetBranchAddress("Mu1TMLastStationAngTight", &Mu1TMLastStationAngTight_);
bmmTree_->SetBranchAddress("Mu1TMOneStationAngTight", &Mu1TMOneStationAngTight_);
bmmTree_->SetBranchAddress("Mu1TMLastStationOptimizedBarrelLowPtTight", &Mu1TMLastStationOptimizedBarrelLowPtTight_);
bmmTree_->SetBranchAddress("Mu2TrackerMuonArbitrated", &Mu2TrackerMuonArbitrated_);
bmmTree_->SetBranchAddress("Mu2TMLastStationTight", &Mu2TMLastStationTight_);
bmmTree_->SetBranchAddress("Mu2TMOneStationTight", &Mu2TMOneStationTight_);
bmmTree_->SetBranchAddress("Mu2TMLastStationOptimizedLowPtTight", &Mu2TMLastStationOptimizedLowPtTight_);
bmmTree_->SetBranchAddress("Mu2TMLastStationAngTight", &Mu2TMLastStationAngTight_);
bmmTree_->SetBranchAddress("Mu2TMOneStationAngTight", &Mu2TMOneStationAngTight_);
bmmTree_->SetBranchAddress("Mu2TMLastStationOptimizedBarrelLowPtTight", &Mu2TMLastStationOptimizedBarrelLowPtTight_);
bmmTree_->SetBranchAddress("Mu1SoftID", &Mu1SoftID_);
bmmTree_->SetBranchAddress("Mu2SoftID", &Mu2SoftID_);
bmmTree_->SetBranchAddress("Mu1Pt_beffit", &Mu1Pt_beffit_);
bmmTree_->SetBranchAddress("Mu1Pz_beffit", &Mu1Pz_beffit_);
bmmTree_->SetBranchAddress("Mu1Eta_beffit", &Mu1Eta_beffit_);
bmmTree_->SetBranchAddress("Mu1Phi_beffit", &Mu1Phi_beffit_);
bmmTree_->SetBranchAddress("Mu2Pt_beffit", &Mu2Pt_beffit_);
bmmTree_->SetBranchAddress("Mu2Pz_beffit", &Mu2Pz_beffit_);
bmmTree_->SetBranchAddress("Mu2Eta_beffit", &Mu2Eta_beffit_);
bmmTree_->SetBranchAddress("Mu2Phi_beffit", &Mu2Phi_beffit_);
bmmTree_->SetBranchAddress("BdMu1Pt_beffit", &BdMu1Pt_beffit_);
bmmTree_->SetBranchAddress("BdMu1Pz_beffit", &BdMu1Pz_beffit_);
bmmTree_->SetBranchAddress("BdMu1Eta_beffit", &BdMu1Eta_beffit_);
bmmTree_->SetBranchAddress("BdMu1Phi_beffit", &BdMu1Phi_beffit_);
bmmTree_->SetBranchAddress("BdMu2Pt_beffit", &BdMu2Pt_beffit_);
bmmTree_->SetBranchAddress("BdMu2Pz_beffit", &BdMu2Pz_beffit_);
bmmTree_->SetBranchAddress("BdMu2Eta_beffit", &BdMu2Eta_beffit_);
bmmTree_->SetBranchAddress("BdMu2Phi_beffit", &BdMu2Phi_beffit_);
bmmTree_->SetBranchAddress("BdM_nofit", &BdM_nofit_);
bmmTree_->SetBranchAddress("BdPhi_nofit", &BdPhi_nofit_);
bmmTree_->SetBranchAddress("BdEta_nofit", &BdEta_nofit_);
bmmTree_->SetBranchAddress("BdPt_nofit", &BdPt_nofit_);
bmmTree_->SetBranchAddress("BdPz_nofit", &BdPz_nofit_);
bmmTree_->SetBranchAddress("Mu1Chi2", &Mu1Chi2_);
bmmTree_->SetBranchAddress("Mu1nHits", &Mu1nHits_);
bmmTree_->SetBranchAddress("Mu2Chi2", &Mu2Chi2_);
bmmTree_->SetBranchAddress("Mu2nHits", &Mu2nHits_);
bmmTree_->SetBranchAddress("Mu1pixH", &Mu1pixH_);
bmmTree_->SetBranchAddress("Mu1trkH", &Mu1trkH_);
bmmTree_->SetBranchAddress("Mu2pixH", &Mu2pixH_);
bmmTree_->SetBranchAddress("Mu2trkH", &Mu2trkH_);
bmmTree_->SetBranchAddress("Mu1d0", &Mu1d0_);
bmmTree_->SetBranchAddress("Mu2d0", &Mu2d0_);
bmmTree_->SetBranchAddress("Mu1dz", &Mu1dz_);
bmmTree_->SetBranchAddress("Mu2dz", &Mu2dz_);
bmmTree_->SetBranchAddress("BdLxy", &BdLxy_);
bmmTree_->SetBranchAddress("BdLxyErr", &BdLxyErr_);
bmmTree_->SetBranchAddress("BdCt", &BdCt_);
bmmTree_->SetBranchAddress("BdCt3D", &BdCt3D_);
bmmTree_->SetBranchAddress("BdCt2D", &BdCt2D_);
bmmTree_->SetBranchAddress("BdCt2DBS", &BdCt2DBS_);
bmmTree_->SetBranchAddress("BdCt2DMC", &BdCt2DMC_);
bmmTree_->SetBranchAddress("BdCt3DMC", &BdCt3DMC_);
bmmTree_->SetBranchAddress("BdCtMPV", &BdCtMPV_);
bmmTree_->SetBranchAddress("BdCt3Drefit", &BdCt3Drefit_);
bmmTree_->SetBranchAddress("BdCt2Drefit", &BdCt2Drefit_);
bmmTree_->SetBranchAddress("BdCtMPVrefit", &BdCtMPVrefit_);
bmmTree_->SetBranchAddress("BdCtErr", &BdCtErr_);
bmmTree_->SetBranchAddress("BdCtErr3D", &BdCtErr3D_);
bmmTree_->SetBranchAddress("BdCtErr2D", &BdCtErr2D_);
bmmTree_->SetBranchAddress("BdCtErr2DBS", &BdCtErr2DBS_);
bmmTree_->SetBranchAddress("BdCtErr2DClosestZ", &BdCtErr2DClosestZ_);
bmmTree_->SetBranchAddress("BdCtErr2D2", &BdCtErr2D2_);
bmmTree_->SetBranchAddress("BdCtErrMPV", &BdCtErrMPV_);
bmmTree_->SetBranchAddress("BdCtErr3Drefit", &BdCtErr3Drefit_);
bmmTree_->SetBranchAddress("BdCtErr2Drefit", &BdCtErr2Drefit_);
bmmTree_->SetBranchAddress("BdCtErrMPVrefit", &BdCtErrMPVrefit_);
bmmTree_->SetBranchAddress("BdCtErr2DBSOld", &BdCtErr2DBSOld_);
bmmTree_->SetBranchAddress("BdCt2DBSOld", &BdCt2DBSOld_);
bmmTree_->SetBranchAddress("BdCtErr2DClosestZOld", &BdCtErr2DClosestZOld_);
bmmTree_->SetBranchAddress("BdCt2DPVClosestZOld", &BdCt2DPVClosestZOld_);
bmmTree_->SetBranchAddress("BdCtErr2DOld", &BdCtErr2DOld_);
bmmTree_->SetBranchAddress("BdCt2DOld", &BdCt2DOld_);

bmmTree_->SetBranchAddress("TrackMultiplicity", &TrackMultiplicity_);
bmmTree_->SetBranchAddress("TrackMultiplicityBp", &TrackMultiplicityBp_);
bmmTree_->SetBranchAddress("TrackMultiplicityBd", &TrackMultiplicityBd_);
bmmTree_->SetBranchAddress("MuonMultiplicity", &MuonMultiplicity_);
bmmTree_->SetBranchAddress("ElectronMultiplicity", &ElectronMultiplicity_);


}
