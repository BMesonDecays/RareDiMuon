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


}
