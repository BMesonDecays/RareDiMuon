// -*- C++ -*-
//
// Package:    RareDiMuon/BMMAnalyzer
// Class:      BMMAnalyzer
//
/**\class BMMAnalyzer BMMAnalyzer.cc RareDiMuon/BMMAnalyzer/plugins/BMMAnalyzer.cc

 Description: [one line class summary]

 Implementation:
     [Notes on implementation]
*/
//
// Original Author:  Alibordi Muhammad
//         Created:  Wed, 29 Jul 2026 19:43:56 GMT
//
//

#include <memory>
//============================================================
#include "RareDiMuon/BMMAnalyzer/interface/KinematicConstrainedFit.h"
#include "RareDiMuon/BMMAnalyzer/interface/BMMRootTree.h"
#include "RareDiMuon/BMMAnalyzer/interface/BMMAnalyzer.h"
#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/one/EDAnalyzer.h"

#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"

#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/Utilities/interface/InputTag.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/TrackReco/interface/TrackFwd.h"
using namespace std;
using namespace edm;
using namespace reco;
BMMAnalyzer::BMMAnalyzer(const edm::ParameterSet& iConfig):
theConfig_(iConfig),
	nominalJpsiMass( 3.096916 ),
	nominalPsiMass( 3.096916 ),
	nominalPhiMass(1.019 ),
	nominalElectronMass(0.00051099893),
	nominalMuonMass(0.1056583),
	nominalPiZeroMass(0.1349768),
	nominalEtaMesonMass(0.547862),
	nominalEtaPrimeMass(0.957780),
	nominalKaonMass(0.493677)
  {

  generatorInfoTok                  = consumes<GenRunInfoProduct, edm::InRun>(edm::InputTag("generator"));
	genFilterTok                      = consumes<GenFilterInfo, edm::InLumi>(edm::InputTag("genFilterEfficiencyProducer"));
	isMCstudy_                        = iConfig.getParameter<bool>("isMCstudy");
	isMINIAOD_                        = iConfig.getParameter<bool>("isMINIAOD");
	genParticlesLabel                 = iConfig.getParameter<edm::InputTag>("genParticlesLabel");
	genParticlesTok                   = consumes<edm::View<reco::GenParticle>>(genParticlesLabel);
	MuonTag                           = iConfig.getParameter<edm::InputTag>("MuonTag");
	MuonTagTok                        = consumes<std::vector<pat::Muon>>(MuonTag);
	JetTag                            = iConfig.getParameter<edm::InputTag>("JetTag");
	JetTagTok                         = consumes<std::vector<pat::Jet>>(JetTag);
	PFCandTag                         = iConfig.getParameter<edm::InputTag>("pfCandTag");
	PFCandTagTok                      = consumes<std::vector<pat::PackedCandidate>>(PFCandTag);

	ElectronTag                       = iConfig.getParameter<edm::InputTag>("ElectronTag");
	ElectronTagTok                    = consumes<edm::View<pat::Electron>>(ElectronTag);

	PUInfo                            = iConfig.getParameter<edm::InputTag>("PUInfo");
	PUInfoTok                         = consumes<edm::View<PileupSummaryInfo>>(PUInfo);
	vertexBeamSpot                    = iConfig.getParameter<edm::InputTag>("vertexBeamSpot");
	vertexBeamSpotTok                 = consumes<reco::BeamSpot>(vertexBeamSpot);
	primaryvertex                     = iConfig.getParameter<edm::InputTag>("primaryvertex");
	primaryvertexTok                  = consumes<std::vector<reco::Vertex>>(primaryvertex);
	triggerbits                       = iConfig.getParameter<edm::InputTag>("triggerbits");
	triggerbitsTok                    = consumes<edm::TriggerResults>(triggerbits);
 


  trackBuilderTok                   = esConsumes(edm::ESInputTag("", "TransientTrackBuilder"));
	theBFieldTok                      = esConsumes<MagneticField, IdealMagneticFieldRecord>();
	
	


	StoreDeDxInfo_                    = iConfig.getParameter<bool>("StoreDeDxInfo");
	JpsiMassWindowBeforeFit_          = iConfig.getParameter<double>("JpsiMassWindowBeforeFit");
	JpsiMassWindowAfterFit_           = iConfig.getParameter<double>("JpsiMassWindowAfterFit");
	JpsiPtCut_                        = iConfig.getParameter<double>("JpsiPtCut");
	KaonTrackPtCut_                   = iConfig.getParameter<double>("KaonTrackPtCut");//https://arxiv.org/pdf/1307.2782.pdf
	PsiMassWindowBeforeFit_           = iConfig.getParameter<double>("PsiMassWindowBeforeFit");
	PsiMassWindowAfterFit_            = iConfig.getParameter<double>("PsiMassWindowAfterFit");
	PhiMassWindowBeforeFit_           = iConfig.getParameter<double>("PhiMassWindowBeforeFit");
	PhiMassWindowAfterFit_            = iConfig.getParameter<double>("PhiMassWindowAfterFit");
	BsLowerMassCutBeforeFit_          = iConfig.getParameter<double>("BsLowerMassCutBeforeFit");
	BsUpperMassCutBeforeFit_          = iConfig.getParameter<double>("BsUpperMassCutBeforeFit");
	BdLowerMassCutBeforeFit_          = iConfig.getParameter<double>("BdLowerMassCutBeforeFit");
	BdUpperMassCutBeforeFit_          = iConfig.getParameter<double>("BdUpperMassCutBeforeFit");
	BsLowerMassCutAfterFit_           = iConfig.getParameter<double>("BsLowerMassCutAfterFit");
	BsUpperMassCutAfterFit_           = iConfig.getParameter<double>("BsUpperMassCutAfterFit");
	BdPDGMass_                        = iConfig.getParameter<double>("BdPDGMass");
	BpPDGMass_                        = iConfig.getParameter<double>("BpPDGMass");
	BsPDGMass_                        = iConfig.getParameter<double>("BsPDGMass");
	outputFile_                       = iConfig.getUntrackedParameter<std::string>("outputFile");
	verbose_                          = iConfig.getParameter<bool>("verbose");
	TestVerbose_                      = iConfig.getParameter<bool>("TestVerbose");
	hltProcess_                       = iConfig.getUntrackedParameter<std::string>("HLTprocess","HLT");
	hltConfigInitialized_             = false;



  muMVACut_                         = iConfig.getParameter<double>("muMVACut");
	event_counter_ = 0;
	elecounter_    = 0;
	muoncounter_   = 0;
	jetcounter_    = 0;
	tagmucounter_  = 0;
    edm::LogInfo("B0\to MuMu analysis ")<< "Initializing B0 to MuMu  analyser  - Output file: " << outputFile_ <<"\n";
  }
    

BMMAnalyzer::~BMMAnalyzer() {
}

void BMMAnalyzer::beginJob() {
  bmmRootTree_ = new BMMRootTree();
  bmmRootTree_->createTree(outputFile_);

  muonMVAIDProducer_ = new MuonMVAID(theConfig_);
}
void BMMAnalyzer::beginRun(const edm::Run& iRun, const edm::EventSetup& iSetup)
{
    bool changed = true;
    hltConfigInitialized_ = hltConfig_.init(iRun, iSetup, hltProcess_, changed);
    if (!hltConfigInitialized_) {
        edm::LogError("BMMAnalyzer") 
            << "HLTConfigProvider::init failed for process: " << hltProcess_;
        return;
    }
    if (changed){
		 edm::LogInfo("BMMAnalyzer")
            << "HLT menu changed. Table: " << hltConfig_.tableName();

	}
       
}
//------------Do not know when to use this function------------------
void BMMAnalyzer::endRun(const edm::Run& iRun, const edm::EventSetup& iSetup)
{


   edm::Handle<GenRunInfoProduct> genRunInfo;
   iRun.getByToken(generatorInfoTok, genRunInfo);


    if (!genRunInfo.isValid()) {
      edm::LogWarning("GenRunInfo") << "GenRunInfoProduct not found!";
      return;
    }

      genXsec_   = genRunInfo->internalXSec().value();
	  genXsecErr_ = genRunInfo->internalXSec().error();


}
void BMMAnalyzer::beginLuminosityBlock(const edm::LuminosityBlock& iLumi,const edm::EventSetup& iSetup)
{
    // nothing needed here for now
}
void BMMAnalyzer::endLuminosityBlock(const edm::LuminosityBlock& iLumi, const edm::EventSetup& iSetup)
{
    edm::Handle<GenFilterInfo> genFilter;
    iLumi.getByToken(genFilterTok, genFilter);

    if (!genFilter.isValid()) {
        std::cout << "GenFilterInfo not found" << std::endl;
        return;
    }

    filterEff_ = genFilter->filterEfficiency(-1);
    filterEffErr_ = genFilter->filterEfficiencyError(-1);
}

std::vector<std::string>BMMAnalyzer::getFiltersForPath(const std::string& pathName) const
{
    std::vector<std::string> filters;
    if (!hltConfigInitialized_) return filters;
	const std::vector<std::string>& modules = hltConfig_.moduleLabels(pathName);

    // Walk backwards through modules; collect terminal EDFilter-type modules.
    // Stop as soon as we leave the filter region (hit a producer going backward).
    for (int iMod = static_cast<int>(modules.size()) - 1; iMod >= 0; --iMod) {
        const std::string& mod     = modules[iMod];
        const std::string  modType = hltConfig_.moduleType(mod);
        const std::string  edmType = hltConfig_.moduleEDMType(mod);

        // Skip pure bookkeeping modules that never write TriggerObjects
        if (modType == "HLTBool" || modType == "TriggerResultsFilter") continue;
        if (edmType == "EDFilter") {
            filters.push_back(mod);
        } else {
            // Once we walk back into producer territory, stop
            if (!filters.empty()) break;
        }
    }
    return filters;
}
// ------------ method called for each event  ------------
void BMMAnalyzer::analyze(const edm::Event& iEvent, const edm::EventSetup& iSetup) {
  using namespace edm;
  event_counter_++;
	int nBs=0;
	bmmRootTree_->resetEntries();
	

	bmmRootTree_->runNumber_   = iEvent.id().run();
	bmmRootTree_->eventNumber_ = (unsigned int)iEvent.id().event();
	bmmRootTree_->lumiSection_ = iEvent.luminosityBlock();
	
	if(isMCstudy_){
		edm:: Handle<edm::View<PileupSummaryInfo> > PUinfo;
		iEvent.getByToken( PUInfoTok, PUinfo);
		edm::View<PileupSummaryInfo>::const_iterator PVI;
		int numInteraction = 0;
		int numTrueInteraction =0;
		for(PVI = PUinfo->begin(); PVI != PUinfo->end(); ++PVI){
			if (PVI->getBunchCrossing()==0){
				numTrueInteraction += PVI->getTrueNumInteractions();
				numInteraction += PVI->getPU_NumInteractions();
        if (verbose_ == true){
            std::cout << "PU info: " << numInteraction << " interactions, " << numTrueInteraction << " true interactions" << "\n";
        }
				}
				bmmRootTree_->PUinteraction_ = numInteraction;
				bmmRootTree_->PUTrueinteraction_ = numTrueInteraction;
			}	
    }
	
	
	const auto& theBField             = iSetup.getData(theBFieldTok);
	const auto& trackBuilder          = iSetup.getData(trackBuilderTok);
	edm::Handle<reco::BeamSpot> vertexBeamSpot ;
	iEvent.getByToken(vertexBeamSpotTok,vertexBeamSpot);
	edm::Handle<std::vector<reco::Vertex>> recVtxs;
	iEvent.getByToken(primaryvertexTok, recVtxs);
	if (!vertexBeamSpot.isValid() || recVtxs->empty()) {return;}
	edm::Handle<std::vector<pat::Muon>> allmuons;
        iEvent.getByToken(MuonTagTok, allmuons);
	edm::Handle<std::vector<pat::PackedCandidate>> pfCandidates;
	iEvent.getByToken(PFCandTagTok, pfCandidates);

	 edm::Handle<edm::View<reco::GenParticle> > genParticles;
   if(isMCstudy_)
              {
                     iEvent.getByToken(genParticlesTok, genParticles);
                     if(verbose_ == true){
                         std::cout<<"genparticles size : "<<genParticles->size()<<"\n";
                     }
                     fillMCInfo(genParticles);
               }



	//bmmRootTree_->nMuons_ = muons->size();
  if (verbose_ == true){
      std::cout<<"Number of muons: "<<allmuons->size()<<"\n";
  }
	
    

	

         BSx = vertexBeamSpot->x0(); 
         BSy = vertexBeamSpot->y0();
         BSz = vertexBeamSpot->z0(); 
      //   BSdx = vertexBeamSpot->x0Error();
       //  BSdy = vertexBeamSpot->y0Error(); 
       //  BSdz = vertexBeamSpot->z0Error(); 
         BSdxdz = vertexBeamSpot->dxdz();
         BSdydz = vertexBeamSpot->dydz(); 
        // BSsigmaZ = vertexBeamSpot->sigmaZ(); 
        // BSdsigmaZ = vertexBeamSpot->sigmaZ0Error();



  
  //bmmRootTree_->NVertices_ = recVtxs->size();
  if (verbose_ == true){
      std::cout<<"Number of vertices: "<<recVtxs->size()<<"\n";
  }
  //double MinPtVertex = 0.;
//cout<<recVtxs<<"\n";
//==============================================================================================VERTEX 
  for(size_t iVtx = 0; iVtx < recVtxs->size(); ++ iVtx)
 { 
           VtxIndex = iVtx;
         //  cout<<iVtx<<"\n";
         // const Vertex &RecVtx = (*recVtxs)[iVtx];
         /*   
         //cout<<vtx<<"\n";
           double PtSumVertex = 0.;
           for (reco::Vertex::trackRef_iterator trackvertex = vtx.tracks_begin(); trackvertex != vtx.tracks_end(); trackvertex++)
           {//  cout<<trackvertex<<"\n";
          cout<<"pt: "<<(**trackvertex).pt()<<"\n";
          const reco::Track & VtxTrack = *(trackvertex->get());
          //const pat::PackedCandidate & VtxTrack = *(trackvertex->get());
          PtSumVertex = PtSumVertex + abs(VtxTrack.pt());
          // cout<<"ptsumvertex: "<<PtSumVertex<<"\n";
           }
           if(PtSumVertex > MinPtVertex)
          {int VtxIndex = -99;
           VtxIndex = iVtx;
           MinPtVertex = PtSumVertex;
           cout<<"minvertex"<<MinPtVertex<<"\n";
           }*/
 }//-----------------------------------------------------VERTEX LOOP ENDS

//===================================================================Save as PV the one with the highest Pt (called MinPtVertex)
      const reco::Vertex &RecVtx = (*recVtxs)[VtxIndex];


  if(VtxIndex!=-99) /// Use PV
    {
      bmmRootTree_->isPV_ = 1;
      PVx = RecVtx.x();
      PVy= RecVtx.y();
      PVz= RecVtx.z();
      PVerrx=RecVtx.xError();
      PVerry=RecVtx.yError();
      PVerrz=RecVtx.zError();
    }
  else {  /// Use BS
            bmmRootTree_->isBS_ = 1;
            PVx=BSx;
            PVy=BSy;
            PVz=BSz;
            PVerrx=BSdx;
            PVerry=BSdy;
            PVerrz=BSdz;
            if (verbose_ == true){
                std::cout<<PVerrz<<"\n";
            }
       }

             bmmRootTree_->getVtx(BSx,BSy,BSz,PVx,PVy,PVz,PVerrx,PVerry,PVerrz);
             
             bmmRootTree_->BSdx_ = BSdx;
             bmmRootTree_->BSdy_ = BSdy;
             bmmRootTree_->BSdz_ = BSdz;
             bmmRootTree_->BSsigmaZ_ = BSsigmaZ;
             bmmRootTree_->BSdsigmaZ_ = BSdsigmaZ;
             bmmRootTree_->BSdxdz_ = vertexBeamSpot->dxdz();
             bmmRootTree_->BSdydz_ = vertexBeamSpot->dydz();

 if(verbose_ == true){
                         std::cout<<"BeamSpot   (x,y,z) = ("<< BSx << ", " << BSy << ", "<< BSz << ")\n";
                         std::cout<<"PrimaryVtx (x,y,z) = ("<< PVx <<" , " << PVy << ", "<< PVz << ")\n";
                     }




//Muons 

for(size_t i=0; i < allmuons->size(); ++i)
          {
                    const pat::Muon & mu1 = (*allmuons)[i];
                    if (mu1.innerTrack().isNull()){continue;}
                    if(verbose_ == true)
                        {
                                std::cout<<"Got one muon "<<mu1.pt()<<std::endl;
                        }


                   for (size_t j=i+1; j < allmuons->size(); ++j)
                        {
                              const pat::Muon & mu2 = (*allmuons)[j];
                              if (mu2.innerTrack().isNull()){continue;}	   
                              //  cout<<"mu2pt: "<<mu2.pt()<<"\n";
                              if(verbose_ == true)
                                  {
                                         std::cout<<"Got the second muon "<<mu2.pt()<<std::endl;
                                   }
 
                   bmmRootTree_->Mu1SoftID_ = mu1.passed(reco::Muon::SoftCutBasedId);
                   bmmRootTree_->Mu2SoftID_ = mu2.passed(reco::Muon::SoftCutBasedId);
                   if(!mu1.isGlobalMuon() && !mu1.isTrackerMuon()) continue; // skip if mu1 is not GLB or TRK (PASS IF LooseMuId)
                   if(!mu2.isGlobalMuon() && !mu2.isTrackerMuon()) continue; // skip if mu2 is not GLB or TRK (PASS IF LooseMuId)

                             if(verbose_==true) {
                                          std::cout << "******mu1.isGlobalMuon() == "<<mu1.isGlobalMuon() << "\n";
                                          std::cout << "      mu1.isTrackerMuon()== "<<mu1.isTrackerMuon()<< "\n";
                                          std::cout << "      mu2.isGlobalMuon() == "<<mu2.isGlobalMuon() << "\n";
                                          std::cout << "      mu2.isTrackerMuon()== "<<mu2.isTrackerMuon()<< "\n";
                                       }





                                  }//first muon loop close
                                }//muon loop close 


                     /*int isCowboy = 0;
int isSeagull = 0;

float phiPlus = 0.;
float phiMinus = 0.;

// Assign mu+ and mu-
if (mu1.charge() > 0) {

    phiPlus = atan2(mu1.py(), mu1.px());
    phiMinus = atan2(mu2.py(), mu2.px());

} else {

    phiPlus = atan2(mu2.py(), mu2.px());
    phiMinus = atan2(mu1.py(), mu1.px());

}

// wrap difference into [-pi,pi]
float deltaPhi = phiPlus - phiMinus;

if (deltaPhi > TMath::Pi())
    deltaPhi -= 2*TMath::Pi();

if (deltaPhi < -TMath::Pi())
    deltaPhi += 2*TMath::Pi();

if (deltaPhi > 0)
    isCowboy = 1;

else if (deltaPhi < 0)
    isSeagull = 1;*/


    bmmRootTree_->fill();
}

// ------------ method called once each job just after ending the event loop  ------------

void BMMAnalyzer::endJob() {
  
  cout << "Total number of Events          : " << event_counter_ << endl;
  cout << "Total number of Tagged muons    : " << muoncounter_   << endl;
  cout << "Total number of Tagged electrons: " << elecounter_    << endl;
  cout << "Total number of Tagged jets     : " << jetcounter_    << endl;
  cout << "Max amount of Tag muons         : " << tagmucounter_ <<  endl;
  


    int nEvents = event_counter_;


	if (genXsec_ > 0 && filterEff_ > 0 && nEvents > 0) {

    lumiEquivalent_ = nEvents / (genXsec_ * filterEff_);

    double relSigma = (genXsec_ > 0) ? (genXsecErr_ / genXsec_) : 0.0;
    double relEff   = (filterEff_ > 0) ? (filterEffErr_ / filterEff_) : 0.0;

    double relErr = std::sqrt(relSigma*relSigma + relEff*relEff);

    lumiEquivalentErr_ = lumiEquivalent_ * relErr;
}

    

    bmmRootTree_->GenXsec_        = genXsec_;
    bmmRootTree_->GenXsecErr_     = genXsecErr_;
    bmmRootTree_->FilterEff_      = filterEff_;
    bmmRootTree_->FilterEffErr_   = filterEffErr_;
    bmmRootTree_->nEvents_        = nEvents;
    bmmRootTree_->LumiEquivalent_ = lumiEquivalent_;
    bmmRootTree_->LumiEquivalentErr_ = lumiEquivalentErr_;

    std::cout<< " =========================Lumi Calculation============================\n";
	std::cout << "Total number of Events          : " << nEvents << "\n";
	std::cout << "FilterEff = " << filterEff_ << " +/- " << filterEffErr_ <<"\n";
	std::cout << "GenXsec = " << genXsec_ << " +/- " << genXsecErr_ <<"\n";
	std::cout << "LumiEquivalent = " << lumiEquivalent_ << " +/- " << lumiEquivalentErr_ <<"\n";

  bmmRootTree_->fill();    

  bmmRootTree_->writeFile();
  delete bmmRootTree_;
  delete muonMVAIDProducer_;
	      
}

GlobalVector BMMAnalyzer::flightDirection(const reco::Vertex &pv, reco::Vertex &sv){
  GlobalVector res(sv.position().X() - pv.position().X(),
                    sv.position().Y() - pv.position().Y(),
                    sv.position().Z() - pv.position().Z());
  return res;
}



void BMMAnalyzer::fillMCInfo(edm::Handle<edm::View<reco::GenParticle>>& genParticles){
  int iNumberOfBdecays = 0;
  Int_t SVindex =0;
  std::set<int> listOfBmesonIds;
  listOfBmesonIds.insert(511 );   // Bd
  listOfBmesonIds.insert(521 );   // B+
  listOfBmesonIds.insert(10511 );    // B_0*0
  listOfBmesonIds.insert(10521 );    // B_0*+
  listOfBmesonIds.insert(513 );   // B*d
  listOfBmesonIds.insert(523 );   // B*d+
  listOfBmesonIds.insert(10513 );   // B1(L)0
  listOfBmesonIds.insert(10523 );   // B1(L)+
  listOfBmesonIds.insert(20513 );   // B1(H)0
  listOfBmesonIds.insert(20523 );   // B1(H)+
  listOfBmesonIds.insert(515 );    // B2*_0
  listOfBmesonIds.insert(525 );    // B2*_+
  listOfBmesonIds.insert(531 );   // Bs
  listOfBmesonIds.insert(10531 );    // B_s0*_0
  listOfBmesonIds.insert(533 );   // B*s
  listOfBmesonIds.insert(10533 );   // Bs1(L)0
  listOfBmesonIds.insert(20533 );   // Bs1(H)0
  listOfBmesonIds.insert(535 );    // Bs2*_0
  listOfBmesonIds.insert(541 );   // Bc+
  listOfBmesonIds.insert(10541 );   // B*c0+
  listOfBmesonIds.insert(543 );   // B*c+
  listOfBmesonIds.insert(10543 );   // Bc1(L)+
  listOfBmesonIds.insert(20543 );   // Bc1(H)+
  listOfBmesonIds.insert(545 );    // Bc2*_0
  listOfBmesonIds.insert(551 );   // etab(1S)
  listOfBmesonIds.insert(10551 );   // chib(1P)
  listOfBmesonIds.insert(100551 );   // etab(2S)
  listOfBmesonIds.insert(110551 );   // chib(2P)
  listOfBmesonIds.insert(200551 );   // etab(3S)
  listOfBmesonIds.insert(210551 );   // chib(3P)
  listOfBmesonIds.insert(553 );   // upsilon(1S)
  listOfBmesonIds.insert(10553 );   // hb(1P)
  listOfBmesonIds.insert(20553 );   // chib1(1P)
  listOfBmesonIds.insert(30553 );   // upsilon1(1D)
  listOfBmesonIds.insert(100553 );   // upsilon(2S)
  listOfBmesonIds.insert(110553 );   // hb(2P)
  listOfBmesonIds.insert(120553 );   // chib1(2P)
  listOfBmesonIds.insert(130553 );   // upsilon1(2D)
  listOfBmesonIds.insert(200553 );   // upsilon(3S)
  listOfBmesonIds.insert(210553 );   // hb(3P)
  listOfBmesonIds.insert(220553 );   // chib1(3P)
  listOfBmesonIds.insert(300553 );   // upsilon(4S)
  listOfBmesonIds.insert(9000553 );   // upsilon(10860)
  listOfBmesonIds.insert(9010553 );   // upsilon(11020)
  listOfBmesonIds.insert(555 );   // chib2(1P)
  listOfBmesonIds.insert(10555 );   // etab2(1D)
  listOfBmesonIds.insert(20555 );   // upsilon2(1D)
  listOfBmesonIds.insert(100555 );   // chib2(2P)
  listOfBmesonIds.insert(110555 );   // etab2(2D)
  listOfBmesonIds.insert(120555 );   // upsilon2(2D)
  listOfBmesonIds.insert(200555 );   // chib2(3P)
  listOfBmesonIds.insert(557 );   // upsilon3(1D)
  listOfBmesonIds.insert(100557 );   // upsilon3(2D)
  listOfBmesonIds.insert(5122 );   // lambda_b0
  listOfBmesonIds.insert(5112 );   // sigma_b-
  listOfBmesonIds.insert(5212 );   // sigma_b0
  listOfBmesonIds.insert(5222 );   // sigma_b+
  listOfBmesonIds.insert(5114 );   // sigma*_b-
  listOfBmesonIds.insert(5214 );   // sigma*_b0
  listOfBmesonIds.insert(5224 );   // sigma*_b+
  listOfBmesonIds.insert(5132 );   // Xi_b-
  listOfBmesonIds.insert(5232 );   // Xi_b0
  listOfBmesonIds.insert(5312 );   // Xi'_b-
  listOfBmesonIds.insert(5322 );   // Xi'_b0
  listOfBmesonIds.insert(5314 );   // Xi*_b-
  listOfBmesonIds.insert(5324 );   // Xi*_b0
  listOfBmesonIds.insert(5332 );   // Omega_b-
  listOfBmesonIds.insert(5334 );   // Omega*_b-
  listOfBmesonIds.insert(5142 );   // Xi_bc0
  listOfBmesonIds.insert(5242 );   // Xi_bc+
  listOfBmesonIds.insert(5412 );   // Xi'_bc0
  listOfBmesonIds.insert(5422 );   // Xi'_bc+
  listOfBmesonIds.insert(5414 );   // Xi*_bc0
  listOfBmesonIds.insert(5424 );   // Xi*_bc+
  listOfBmesonIds.insert(5342 );   // Omega_bc0
  listOfBmesonIds.insert(5432 );   // Omega'_bc0
  listOfBmesonIds.insert(5434 );   // Omega*_bc0
  listOfBmesonIds.insert(5442 );   // Omega_bcc+
  listOfBmesonIds.insert(5444 );   // Omega*_bcc+
  listOfBmesonIds.insert(5512 );   // Xi_bb-
  listOfBmesonIds.insert(5522 );   // Xi_bb0
  listOfBmesonIds.insert(5514 );   // Xi*_bb-
  listOfBmesonIds.insert(5524 );   // Xi*_bb0
  listOfBmesonIds.insert(5532 );   // Omega_bb-
  listOfBmesonIds.insert(5524 );   // Omega*_bb-
  listOfBmesonIds.insert(5542 );   // Omega_bbc0
  listOfBmesonIds.insert(5544 );   // Omega*_bbc0
  listOfBmesonIds.insert(554 );   // Omega_bbb-
  /*
  const Candidate * Jpsi = 0;
  const Candidate * Phi = 0;
  const Candidate * mup = 0;
  const Candidate * mum = 0;
  const Candidate * Kp = 0;
  const Candidate * Km = 0;
  const Candidate * Pi = 0;
  const Candidate * Gamma = 0; 
  const Candidate * Eta = 0; 
  const Candidate * EtaPrime = 0; 
*/


  /*for( size_t i = 0; i < genParticles->size(); ++ i ) {
    const reco::GenParticle & genBsCand = (*genParticles)[ i ];
    int MC_particleID=genBsCand.pdgId();
    int absMC_particleID = abs(MC_particleID);
	if(absMC_particleID ==443 ){
		unsigned int numJpsiDaus = genBsCand.numberOfDaughters();
		vector<unsigned int> JpsiMuIdx;
		vector<unsigned int> JpsiPhotoIdx;

		if (	numJpsiDaus > 1 && numJpsiDaus < 6){

 		 for(unsigned int a = 0; a < numJpsiDaus ; a++){
			if(abs(genBsCand.daughter(a)->pdgId() ) == 13){

				JpsiMuIdx.push_back(a);
			}
			if(abs(genBsCand.daughter(a)->pdgId()) == 22){
				JpsiPhotoIdx.push_back(a);

			}

 		 }	// ned of for loop
		} // end of if numJpsiDaus
	//cout << "JpsiPhotoIdx.size() + JpsiMuIdx.size() = " <<  JpsiPhotoIdx.size() + JpsiMuIdx.size() << " = " << numJpsiDaus <<"\n";
	if(JpsiMuIdx.size() == 2){
		  if( JpsiPhotoIdx.size() + JpsiMuIdx.size() == numJpsiDaus &&  genBsCand.daughter(JpsiMuIdx[0])->pdgId() == -genBsCand.daughter(JpsiMuIdx[1])->pdgId()  ) {

		   bmmRootTree_->JpsiGenNumberOfCandidates_++;
	 	   bmmRootTree_->JpsiGenPVx_ = genBsCand.vx();
	           bmmRootTree_->JpsiGenPVy_ = genBsCand.vy();
		   bmmRootTree_->JpsiGenPVz_ = genBsCand.vz();
		   bmmRootTree_->JpsiGenLxyOld_= sqrt( pow( (bmmRootTree_->BSx_ - genBsCand.vx()) , 2) + pow( (bmmRootTree_->BSy_ - genBsCand.vy() ),2 )  );
                   GlobalPoint GenDisplacementFromBeamspot( -1*( (bmmRootTree_->BSx_ -  genBsCand.vx() ) + ( genBsCand.vz() - bmmRootTree_->BSz_) * bmmRootTree_->BSdxdz_ ), -1*( (bmmRootTree_->BSy_ - genBsCand.vy() )+  (genBsCand.vz() - bmmRootTree_->BSz_) * bmmRootTree_->BSdydz_), 0 );
                   bmmRootTree_->JpsiGenLxy_ = GenDisplacementFromBeamspot.perp();
                   bmmRootTree_->JpsiGenLxyOverPt_ = ( GenDisplacementFromBeamspot.x()*genBsCand.px()  +  GenDisplacementFromBeamspot.y()*genBsCand.py()  ) /( genBsCand.px() * genBsCand.px() + genBsCand.py() * genBsCand.py() );
	           bmmRootTree_->JpsiGenPt_ = genBsCand.pt();
		   //cout << "JpsiGenLxy_ : "   << bmmRootTree_->JpsiGenLxy_ << " = " << GenDisplacementFromBeamspot.perp() << endl;
		   //cout << "JpsiGenLxy/Pt:  " << bmmRootTree_->JpsiGenLxyOverPt_ << endl;
		  }
	}
	}
  }*/
}




// ------------ method fills 'descriptions' with the allowed parameters for the module  ------------
void BMMAnalyzer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  //The following says we do not know what parameters are allowed so do no validation
  // Please change this to state exactly what you do use, even if it is no parameters
  edm::ParameterSetDescription desc;
  desc.setUnknown();
  descriptions.addDefault(desc);

  //Specify that only 'tracks' is allowed
  //To use, remove the default given above and uncomment below
  //edm::ParameterSetDescription desc;
  //desc.addUntracked<edm::InputTag>("tracks", edm::InputTag("ctfWithMaterialTracks"));
  //descriptions.addWithDefaultLabel(desc);
}

//define this as a plug-in
DEFINE_FWK_MODULE(BMMAnalyzer);
