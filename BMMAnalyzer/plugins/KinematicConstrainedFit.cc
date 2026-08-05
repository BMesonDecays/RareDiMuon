#include "RareDiMuon/BMMAnalyzer/interface/KinematicConstrainedFit.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/Framework/interface/ESHandle.h"
#include "DataFormats/Common/interface/Handle.h"
using namespace reco;
using namespace edm;
using namespace std;
using namespace pat;
#include <TMath.h>

// Mass contraints should be set to the pg vbalues not feed from four momenta, which in general has windened resolution -Szymon 
//No resonance case - no constaint  - Szymon 


KinematicConstrainedFit::KinematicConstrainedFit(){}
bool KinematicConstrainedFit::doFit(std::vector<reco::TransientTrack> t_tracks, const double muonMass, const double mass1, const double  mass2){
    
	reco::TransientTrack track_MuP = t_tracks[0];
	reco::TransientTrack track_MuM = t_tracks[1];
	//Creating a KinematicParticleFactory
	KinematicParticleFactoryFromTransientTrack pFactory;
	//The mass of a muon and the insignificant mass sigma to avoid singularities in the covariance matrix.
        float muon_sigma = 0.0000000001;
	//initial chi2 and ndf before kinematic fits. The chi2 of the reconstruction is not considered
	float chi = 0.;
	float ndf = 0.;
	std::vector<RefCountedKinematicParticle> allParticlesMu;
	allParticlesMu.push_back(pFactory.particle (track_MuP, muonMass, chi, ndf, muon_sigma));
	allParticlesMu.push_back(pFactory.particle (track_MuM, muonMass, chi, ndf, muon_sigma));
	KinematicParticleVertexFitter Fitter;
        std::vector<RefCountedKinematicParticle> allParticlesTrk;
	RefCountedKinematicTree BsTree = Fitter.fit(allParticlesMu);
	//if the fit fails, do not consider this as candidate
	if(BsTree->isEmpty()) return 0;
	KinematicParticleFitter constFitter;
	double nominalBsMass = 5.36689;
	double bsMSigma = 0.00019;
	KinematicConstraint * bs_const = new MassKinematicConstraint(nominalBsMass, bsMSigma);
        BsTree = constFitter.fit(bs_const,BsTree);
        myTree_B= BsTree;
        if(BsTree->isEmpty()) {
		delete bs_const;
		return 0;
	} 
	BsTree->movePointerToTheTop();
	RefCountedKinematicParticle Bs_branch = BsTree->currentParticle();
	allParticlesTrk.push_back(Bs_branch);
	myTree_B = Fitter.fit(allParticlesTrk);
	if(myTree_B->isEmpty()) {
		delete bs_const;
		return 0;
       	}
	myTree_B->movePointerToTheTop();
	bhadron = myTree_B->currentParticle();
        bVertex = myTree_B->currentDecayVertex();
	if (!bVertex->vertexIsValid()) {
        delete bs_const;
        return 0;
       }
	vtxprob_Bhadron = TMath::Prob(bhadron->chiSquared(), (int)bhadron->degreesOfFreedom());
	delete bs_const;
        return 1;
}
////////////////////////////////////////////////
/////////BsToJpsiPhiVertexFit-fromData//////////
////////////////////////////////////////////////
bool KinematicConstrainedFit::BToMuMuFit(std::vector<reco::TransientTrack> t_tracks, const double muonMass1, const double muonMass2){
  
  // Check that we have exactly 2 tracks (two muons)
  if(t_tracks.size() != 2) return false;
  
  reco::TransientTrack track_Mu1 = t_tracks[0];
  reco::TransientTrack track_Mu2 = t_tracks[1];
  
  KinematicParticleFactoryFromTransientTrack pFactory;
  
  float muon_sigma = 0.0000000001;
  
  float chi = 0.;
  float ndf = 0.;	    
  
  // Create kinematic particles for the two muons
  std::vector<RefCountedKinematicParticle> allParticlesMu;
  allParticlesMu.push_back(pFactory.particle(track_Mu1, muonMass1, chi, ndf, muon_sigma));
  allParticlesMu.push_back(pFactory.particle(track_Mu2, muonMass2, chi, ndf, muon_sigma));
  
  // Perform vertex fit for the two muons (B candidate)
  KinematicParticleVertexFitter Fitter;
  myTree_B = Fitter.fit(allParticlesMu);
  
  if(myTree_B->isEmpty()) return false;
  
  // Move to the top of the tree and get the B particle and vertex
  myTree_B->movePointerToTheTop();
  bhadron = myTree_B->currentParticle();
  bVertex = myTree_B->currentDecayVertex();
  
  if (!bVertex->vertexIsValid()) return false;
  
  // Calculate vertex probability
  vtxprob_Bhadron = TMath::Prob(bhadron->chiSquared(), (int)bhadron->degreesOfFreedom());
  
  // Get the mass of the B candidate (this will be the observable)
  mass_Bhadron = bhadron->currentState().mass();
  
  // Optionally, you can also get other kinematic quantities
  // momenta, etc. if needed
  
  return true;
}