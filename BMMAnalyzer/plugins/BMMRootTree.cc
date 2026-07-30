#include "RareDiMuon/BMMAnalyzer/interface/BMMRootTree.h"

BMMRootTree::BMMRootTree()
	{
		resetEntries();
		bmmgTree_ = 0;
		bmmgFile_ = 0;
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
  bmmgTree_->Branch("PUTrueinteraction",&PUTrueinteraction_,"PUTrueinteraction/I");
  bmmgTree_->Branch("isPV",&isPV_,"isPV/I");
  bmmgTree_->Branch("NTracksPVbeforecut",&NTracksPVbeforecut_,"NTracksPVbeforecut/I");
  bmmgTree_->Branch("NVerticesbeforecut",&NVerticesbeforecut_,"NVerticesbeforecut/I");
  bmmgTree_->Branch("NVerticesaftercut",&NVerticesaftercut_,"NVerticesaftercut/I");
  bmmgTree_->Branch("PVx",&PVx_,"PVx/D");
  bmmgTree_->Branch("PVy",&PVy_,"PVy/D");
  bmmgTree_->Branch("PVz",&PVz_,"PVz/D");
  bmmgTree_->Branch("PVerrx",&PVerrx_,"PVerrx/D");
  bmmgTree_->Branch("PVerry",&PVerry_,"PVerry/D");
  bmmgTree_->Branch("PVerrz",&PVerrz_,"PVerrz/D");
  bmmgTree_->Branch("PVcovariance",&PVcovariance_, "PVcovariance[9]/D");
  bmmgTree_->Branch("PVndof",&PVndof_,"PVndof/D");
  bmmgTree_->Branch("PVrho",&PVrho_,"PVrho/D");
  bmmgTree_->Branch("isBS",&isBS_,"isBS/I");
  bmmgTree_->Branch("BSx",&BSx_,"BSx/D");
  bmmgTree_->Branch("BSy",&BSy_,"BSy/D");
bmmgTree_->Branch("BSsigmaZ",&BSsigmaZ_,"BSsigmaZ/D");
  bmmgTree_->Branch("BSdsigmaZ",&BSdsigmaZ_,"BSdsigmaZ/D");
  bmmgTree_->Branch("dedxTrk",&dedxTrk_,"dedxTrk/D");
  bmmgTree_->Branch("errdedxTrk",&errdedxTrk_,"errdedxTrk/D");
  bmmgTree_->Branch("numdedxTrk",&numdedxTrk_,"numdedxTrk/I");
  bmmgTree_->Branch("triggerbit_HLT_DoubleMu4_LowMass_Displaced", &triggerbit_HLT_DoubleMu4_LowMass_Displaced_,"triggerbit_HLT_DoubleMu4_LowMass_Displaced/I");
  bmmgTree_->Branch("triggerbit_HLT_DoubleMu4_LowMass", &triggerbit_HLT_DoubleMu4_LowMass_,"triggerbit_HLT_DoubleMu4_LowMass/I");
  bmmgTree_->Branch("triggerbit_HLT_DoubleMu4_3_Bs", &triggerbit_HLT_DoubleMu4_3_Bs_,"triggerbit_HLT_DoubleMu4_3_Bs/I");
  bmmgTree_->Branch("triggerbit_HLT_DoubleMu4_3_Photon4_BsToMMG", &triggerbit_HLT_DoubleMu4_3_Photon4_BsToMMG_,"triggerbit_HLT_DoubleMu4_3_Photon4_BsToMMG/I");
  bmmgTree_->Branch("triggerbit_HLT_DoubleMu4_3_Displaced_Photon4_BsToMMG", &triggerbit_HLT_DoubleMu4_3_Displaced_Photon4_BsToMMG_,"triggerbit_HLT_DoubleMu4_3_Displaced_Photon4_BsToMMG/I");
  bmmgTree_->Branch("triggerbit_HLTDimuon4JpsiDisplaced", &triggerbit_HLTDimuon4JpsiDisplaced_,"triggerbit_HLTDimuon4JpsiDisplaced_/I");
  bmmgTree_->Branch("triggerbit_HLTDimuon4JpsiNoVertexing",&triggerbit_HLTDimuon4JpsiNoVertexing_,"triggerbit_HLTDimuon4JpsiNoVertexing_/I");
  bmmgTree_->Branch("triggerbit_HLTDimuon4JpsiTrkTrkDisplaced",&triggerbit_HLTDimuon4JpsiTrkTrkDisplaced_,"triggerbit_HLTDimuon4JpsiTrkTrkDisplaced_/I");
  bmmgTree_->Branch("trigMatch_DoubleMu4_3_Bs", "vector<int>", trigMatch_DoubleMu4_3_Bs_); 
  bmmgTree_->Branch("trigMatch_DoubleMu4_3_LowMass", "vector<int>", trigMatch_DoubleMu4_3_LowMass_); 
  bmmgTree_->Branch("trigMatch_DoubleMu4_LowMass_Displaced", "vector<int>", trigMatch_DoubleMu4_LowMass_Displaced_); 
  bmmgTree_->Branch("trigMatch_DoubleMu4_3_Photon4_BsToMMG", "vector<int>", trigMatch_DoubleMu4_3_Photon4_BsToMMG_);
  bmmgTree_->Branch("trigMatch_DoubleMu4_3_Displaced_Photon4_BsToMMG","vector<int>", trigMatch_DoubleMu4_3_Displaced_Photon4_BsToMMG_); 
  bmmgTree_->Branch("trigMatch_DoubleMu4_JpsiTrkTrk_Displaced", "vector<int>", trigMatch_DoubleMu4_JpsiTrkTrk_Displaced_);
  bmmgTree_->Branch("trigMatch_DoubleMu4_Jpsi_NoVertexing", "vector<int>", trigMatch_DoubleMu4_Jpsi_NoVertexing_);
  bmmgTree_->Branch("trigMatch_DoubleMu4_Jpsi_Displaced", "vector<int>", trigMatch_DoubleMu4_Jpsi_Displaced_);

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
  AngleBsDecayLength_ = dd;
}

void RadiativeRootTree::fill()
{
  bmmgTree_->Fill();
}
void BMMRootTree::readTree(const std::string filename)
{
  bmmgFile_ = new TFile (filename.c_str(), "READ" );
  bmmgTree_ =  (TTree*) bmmgFile_->Get("BMMGTree");
  setBranchAddresses();
}

void BMMRootTree::readTree(std::vector<std::string> filenames){
  TChain * myChain = new TChain("BMMGTree");
  for(std::vector<std::string>::iterator it = filenames.begin(); it != filenames.end(); it++){
    myChain->Add( (*it).c_str());
  }
  bmmgTree_ = myChain;
  setBranchAddresses();
}
void BMMRootTree::setBranchAddresses(){

bmmgTree_->SetBranchAddress("runNumber", &runNumber_);
  bmmgTree_->SetBranchAddress("eventNumber", &eventNumber_);
  bmmgTree_->SetBranchAddress("lumiSection", &lumiSection_ );
  bmmgTree_->SetBranchAddress("GenXsec", &GenXsec_);
  bmmgTree_->SetBranchAddress("GenXsecErr", &GenXsecErr_);
  bmmgTree_->SetBranchAddress("FilterEff", &FilterEff_);
  bmmgTree_->SetBranchAddress("FilterEffErr", &FilterEffErr_);
  bmmgTree_->SetBranchAddress("nEvents", &nEvents_);
  bmmgTree_->SetBranchAddress("LumiEquivalent", &LumiEquivalent_);
  bmmgTree_->SetBranchAddress("LumiEquivalentErr", &LumiEquivalentErr_);


  
  bmmgTree_->SetBranchAddress("PUinteraction", &PUinteraction_);
  bmmgTree_->SetBranchAddress("PUTrueinteraction", &PUTrueinteraction_);
  bmmgTree_->SetBranchAddress("NVerticesbeforecut",&NVerticesbeforecut_);
  bmmgTree_->SetBranchAddress("NVerticesaftercut",&NVerticesaftercut_);
  bmmgTree_->SetBranchAddress("NTracksPVbeforecut",&NTracksPVbeforecut_);
  bmmgTree_->SetBranchAddress("BSx" , &BSx_ );
  bmmgTree_->SetBranchAddress("BSy" , &BSy_ );
  bmmgTree_->SetBranchAddress("BSz", &BSz_ );
  bmmgTree_->SetBranchAddress("BSdx", &BSdx_ );
  bmmgTree_->SetBranchAddress("BSdy"  , &BSdy_ );
  bmmgTree_->SetBranchAddress("BSdz" , &BSdz_ );
  bmmgTree_->SetBranchAddress("BSdxdz",&BSdxdz_);
  bmmgTree_->SetBranchAddress("BSdydz",&BSdydz_);
  bmmgTree_->SetBranchAddress("BSsigmaZ",&BSsigmaZ_);
  bmmgTree_->SetBranchAddress("BSdsigmaZ",&BSdsigmaZ_);

bmmgTree_->SetBranchAddress("PVx", &PVx_);
  bmmgTree_->SetBranchAddress("PVy" , &PVy_);
  bmmgTree_->SetBranchAddress("PVz", &PVz_);
  bmmgTree_->SetBranchAddress("PVerrx", &PVerrx_);
  bmmgTree_->SetBranchAddress("PVerry", &PVerry_);
  bmmgTree_->SetBranchAddress("PVerrz", &PVerrz_);
  bmmgTree_->SetBranchAddress("PVrho", &PVrho_);
  bmmgTree_->SetBranchAddress("PVndof", &PVndof_);
  bmmgTree_->SetBranchAddress("PVcovariance", &PVcovariance_);
  bmmgTree_->SetBranchAddress("isPV", &isPV_);
  bmmgTree_->SetBranchAddress("isBS" , &isBS_);
  bmmgTree_->SetBranchAddress("dedxTrk", &dedxTrk_);
  bmmgTree_->SetBranchAddress("errdedxTrk", &errdedxTrk_);
  bmmgTree_->SetBranchAddress("numdedxTrk", &numdedxTrk_);
  bmmgTree_->SetBranchAddress("costheta", &costheta_);
  bmmgTree_->SetBranchAddress("triggerbit_HLT_DoubleMu4_LowMass_Displaced", &triggerbit_HLT_DoubleMu4_LowMass_Displaced_);
  bmmgTree_->SetBranchAddress("triggerbit_HLT_DoubleMu4_LowMass", &triggerbit_HLT_DoubleMu4_LowMass_);
  bmmgTree_->SetBranchAddress("triggerbit_HLT_DoubleMu4_3_Bs", &triggerbit_HLT_DoubleMu4_3_Bs_);
  bmmgTree_->SetBranchAddress("triggerbit_HLT_DoubleMu4_3_Photon4_BsToMMG", &triggerbit_HLT_DoubleMu4_3_Photon4_BsToMMG_);
  bmmgTree_->SetBranchAddress("triggerbit_HLT_DoubleMu4_3_Displaced_Photon4_BsToMMG", &triggerbit_HLT_DoubleMu4_3_Displaced_Photon4_BsToMMG_);
  bmmgTree_->SetBranchAddress("triggerbit_HLTDimuon4JpsiDisplaced",&triggerbit_HLTDimuon4JpsiDisplaced_);
  bmmgTree_->SetBranchAddress("triggerbit_HLTDimuon4JpsiNoVertexing",&triggerbit_HLTDimuon4JpsiNoVertexing_);
  bmmgTree_->SetBranchAddress("triggerbit_HLTDimuon4JpsiTrkTrkDisplaced_",&triggerbit_HLTDimuon4JpsiTrkTrkDisplaced_);


}
