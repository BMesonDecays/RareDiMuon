#ifndef RareDiMuon_BMMAnalyzer_BMMRootTree
#define RareDiMuon_BMMAnalyzer_BMMRootTree

#include <string>
#include <TROOT.h>
#include <TTree.h>
#include <TFile.h>
#include <TChain.h>
#include <vector>

class BMMRootTree {
public:
	BMMRootTree();
	~BMMRootTree();
	void resetEntries();
	void writeFile();
	void createTree(const std::string filename);
	void readTree(const std::string filename);
	void readTree(std::vector<std::string> filenames);
	void getAngles(const double aa, const double bb, const double cc, const double dd);
	void getVtx(const double aa, const double bb, const double cc, const double dd, const double ee, const double ff, const double gg, const double hh, const double ii);
	void getDeDx(const double f1, const double f2, const int f3);
	void fill();
	void setBranchAddresses();

public:
	int runNumber_;
	int PUinteraction_;
	int PUTrueinteraction_;
	unsigned int eventNumber_;
	int lumiSection_;
	int nEvents_;
	double GenXsec_;
	double GenXsecErr_;
    double FilterEff_;
	double FilterEffErr_;
	double LumiEquivalent_;
	double LumiEquivalentErr_;
	
	int isPV_;
	int NVerticesbeforecut_;
	int NVerticesaftercut_;
	int NTracksPVbeforecut_;
	int isBS_;
	double BSx_;
	double BSy_;
	double BSz_;
	double BSdx_;
	double BSdy_;
	double BSdz_;
	double BSdydz_;
	double BSdxdz_;
	double BSsigmaZ_;
	double BSdsigmaZ_;
	double PVx_;
	double PVy_;
	double PVz_;
	double PVerrx_;
	double PVerry_;
	double PVerrz_;
	double PVndof_;
	double PVrho_;
	double dedxTrk_;
	double errdedxTrk_;
	int numdedxTrk_;
	int triggerbit_HLT_DoubleMu4_LowMass_Displaced_;
	int triggerbit_HLT_DoubleMu4_LowMass_;
	int triggerbit_HLT_DoubleMu4_3_Bs_;
	int triggerbit_HLT_DoubleMu4_3_Photon4_BsToMMG_;
	int triggerbit_HLT_DoubleMu4_3_Displaced_Photon4_BsToMMG_;
	int triggerbit_HLTDimuon4JpsiDisplaced_;
	int triggerbit_HLTDimuon4JpsiNoVertexing_;
	int triggerbit_HLTDimuon4JpsiTrkTrkDisplaced_;

 double costheta_;
  double phi_;
  double cospsi_;
  double Bdcostheta_;
  double Bdphi_;
  double Bdcospsi_;
  double BdcosthetaMC_;
  double BdphiMC_;
  double BdcospsiMC_;
  double AngleB0DecayLength_;
	 
	std::vector<int> *trigMatch_DoubleMu4_3_Bs_; 
	std::vector<int> *trigMatch_DoubleMu4_3_LowMass_; 
	std::vector<int> *trigMatch_DoubleMu4_LowMass_Displaced_; 
	std::vector<int> *trigMatch_DoubleMu4_3_Photon4_BsToMMG_;
	std::vector<int> *trigMatch_DoubleMu4_3_Displaced_Photon4_BsToMMG_; 
	std::vector<int> *trigMatch_DoubleMu4_JpsiTrkTrk_Displaced_; 
	std::vector<int> *trigMatch_DoubleMu4_Jpsi_NoVertexing_;
	std::vector<int> *trigMatch_DoubleMu4_Jpsi_Displaced_;


  double CosDeltaAlpha_;
  double MuMuDCA_;
  double MuMuDistance_;
  double MuMuDistanceSigma_;
  double MuDr1_;
  double MuDr2_;
  double BdCosDeltaAlpha_;
  double BdMuMuDCA_;
  double BdMuMuDistance_;
  double BdMuMuDistanceSigma_;
  double BdMuDr1_;
  double BdMuDr2_;
  int    MuonCat1_;
  int    MuonCat2_;
   int    Mu1GlobalMuonPromptTight_;
  int    Mu2GlobalMuonPromptTight_;
  int    Mu1TrackerMuonArbitrated_;
  int    Mu1TMLastStationTight_;
  int    Mu1TMOneStationTight_;
  int    Mu1TMLastStationOptimizedLowPtTight_;
  int    Mu1TMLastStationAngTight_;
  int    Mu1TMOneStationAngTight_;
  int    Mu1TMLastStationOptimizedBarrelLowPtTight_;
  int    Mu2TrackerMuonArbitrated_;
  int    Mu2TMLastStationTight_;
  int    Mu2TMOneStationTight_;
  int    Mu2TMLastStationOptimizedLowPtTight_;
  int    Mu2TMLastStationAngTight_;
  int    Mu2TMOneStationAngTight_;
  int    Mu2TMLastStationOptimizedBarrelLowPtTight_;


  int    Mu1SoftID_;
  int    Mu2SoftID_;

   double Mu1Pt_beffit_;
  double Mu1Pz_beffit_;
  double Mu1Eta_beffit_;
  double Mu1Phi_beffit_;
  double Mu2Pt_beffit_;
  double Mu2Pz_beffit_;
  double Mu2Eta_beffit_;
  double Mu2Phi_beffit_;
  double BdMu1Pt_beffit_;
  double BdMu1Pz_beffit_;
  double BdMu1Eta_beffit_;
  double BdMu1Phi_beffit_;
  double BdMu2Pt_beffit_;
  double BdMu2Pz_beffit_;
  double BdMu2Eta_beffit_;
  double BdMu2Phi_beffit_;



  double BdM_nofit_;
  double BdPhi_nofit_;
  double BdEta_nofit_;
  double BdPt_nofit_;
  double BdPz_nofit_;

  double Mu1Chi2_;
  int    Mu1nHits_;
  double Mu2Chi2_;
  int    Mu2nHits_;
  int    Mu1pixH_;
  int    Mu1trkH_;
  int    Mu2pixH_;
  int    Mu2trkH_;

  double Mu1d0_;
  double Mu2d0_;
  double Mu1dz_;
  double Mu2dz_;


  double BdLxy_;
double BdLxyErr_;

double BdCt_;
double BdCt3D_;
double BdCt2D_;
double BdCt2DBS_;
double BdCt2DMC_;
double BdCt3DMC_;
double BdCtMPV_;
double BdCt3Drefit_;
double BdCt2Drefit_;
double BdCtMPVrefit_;
double BdCtErr_;
double BdCtErr3D_;
double BdCtErr2D_;
double BdCtErr2DBS_;
double BdCtErr2DClosestZ_;
double BdCtErr2D2_;
double BdCtErrMPV_;
double BdCtErr3Drefit_;
double BdCtErr2Drefit_;
double BdCtErrMPVrefit_;
double BdCtErr2DBSOld_;
double BdCt2DBSOld_;

double BdCtErr2DClosestZOld_;
double BdCt2DPVClosestZOld_;
double BdCtErr2DOld_;
double BdCt2DOld_;



 int    TrackMultiplicity_ ;
  int    TrackMultiplicityBp_ ;
  int    TrackMultiplicityBd_ ;
  int    MuonMultiplicity_ ;
  int    ElectronMultiplicity_;
// arrays
	double PVcovariance_[9];
	TFile* bmmFile_;
	TTree* bmmTree_;
};

#endif
