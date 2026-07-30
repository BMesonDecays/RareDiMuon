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


	 
	std::vector<int> *trigMatch_DoubleMu4_3_Bs_; 
	std::vector<int> *trigMatch_DoubleMu4_3_LowMass_; 
	std::vector<int> *trigMatch_DoubleMu4_LowMass_Displaced_; 
	std::vector<int> *trigMatch_DoubleMu4_3_Photon4_BsToMMG_;
	std::vector<int> *trigMatch_DoubleMu4_3_Displaced_Photon4_BsToMMG_; 
	std::vector<int> *trigMatch_DoubleMu4_JpsiTrkTrk_Displaced_; 
	std::vector<int> *trigMatch_DoubleMu4_Jpsi_NoVertexing_;
	std::vector<int> *trigMatch_DoubleMu4_Jpsi_Displaced_;

// arrays
	double PVcovariance_[9];
	TFile* bmmFile_;
	TTree* bmmTree_;
};

#endif
