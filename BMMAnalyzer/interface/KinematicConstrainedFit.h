#ifndef RareDiMuon_BMMAnalyzer_KinematicConstrainedFit_h
#define RareDiMuon_BMMAnalyzer_KinematicConstrainedFit_h


#include "DataFormats/VertexReco/interface/Vertex.h"
#include "DataFormats/VertexReco/interface/VertexFwd.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/TrackReco/interface/TrackFwd.h"
#include "TrackingTools/TransientTrack/interface/TransientTrackBuilder.h"
#include "TrackingTools/Records/interface/TransientTrackRecord.h"
#include "TrackingTools/TransientTrack/interface/TransientTrack.h"
#include "RecoVertex/VertexPrimitives/interface/TransientVertex.h"
#include "RecoVertex/KalmanVertexFit/interface/KalmanVertexFitter.h"
#include "RecoVertex/KinematicFitPrimitives/interface/ParticleMass.h"
#include "RecoVertex/KinematicFitPrimitives/interface/MultiTrackKinematicConstraint.h"
#include "RecoVertex/KinematicFit/interface/TwoTrackMassKinematicConstraint.h"
#include "RecoVertex/KinematicFit/interface/CombinedKinematicConstraint.h"
#include "RecoVertex/KinematicFit/interface/MultiTrackPointingKinematicConstraint.h"
#include "RecoVertex/KinematicFitPrimitives/interface/KinematicParticleFactoryFromTransientTrack.h"
#include "RecoVertex/KinematicFit/interface/KinematicConstrainedVertexFitter.h"
#include "RecoVertex/KinematicFit/interface/KinematicParticleVertexFitter.h"
#include "RecoVertex/KinematicFit/interface/KinematicParticleFitter.h"
#include "RecoVertex/KinematicFit/interface/MassKinematicConstraint.h"
#include "RecoVertex/KinematicFitPrimitives/interface/ParticleKinematicLinearizedTrackStateFactory.h"
#include "RecoVertex/KinematicFitPrimitives/interface/RefCountedKinematicVertex.h"
#include "RecoVertex/KinematicFitPrimitives/interface/RefCountedKinematicParticle.h"
#include "RecoVertex/KinematicFitPrimitives/interface/RefCountedKinematicTree.h"
#include "RecoVertex/KinematicFitPrimitives/interface/KinematicState.h"
#include "DataFormats/GeometryVector/interface/GlobalVector.h"
#include "DataFormats/GeometryVector/interface/GlobalPoint.h"
#include "TrackingTools/TrajectoryState/interface/FreeTrajectoryState.h"
#include "MagneticField/Engine/interface/MagneticField.h"
#include "MagneticField/Records/interface/IdealMagneticFieldRecord.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/Framework/interface/ESHandle.h"
#include "DataFormats/Common/interface/Handle.h"
#include <memory>
#include <cstddef>
#include <cfloat>
#include <string>
#include <vector>
#include "TLorentzVector.h"
#include "TVector3.h"
#include "TVector.h"
#include "TMatrixD.h"
#include "TLorentzRotation.h"
#include <iostream>
#include <TMath.h>


// ---------------------------------------------------------------------------
//  Kinematic vertex fits for the B -> h h final states used in the
//  B0 -> mu+ mu- analysis.
//
//  All fits share the same output interface: after a successful fit the
//  B-hadron particle, its decay vertex and the refitted daughters are
//  available through the getters.  Daughters are returned in the same order
//  as the input transient tracks, so the caller can recover the refitted
//  muon / kaon momenta without bookkeeping.
//
//  The mass hypothesis is always passed in by the caller and should be the
//  PDG value, never a value derived from the reconstructed four-momenta
//  (which carries the tracking resolution into the constraint).
// ---------------------------------------------------------------------------

class KinematicConstrainedFit {
public:
  KinematicConstrainedFit();
  ~KinematicConstrainedFit() {}

  // Generic unconstrained vertex fit. masses.size() must equal tracks.size().
  bool fitVertex(const std::vector<reco::TransientTrack>& tracks,
                 const std::vector<double>& masses);

  // B(s,d) -> mu+ mu-. No mass constraint: the dimuon mass is the observable.
  bool BToMuMuFit(const std::vector<reco::TransientTrack>& tracks,
                  const double muonMass1, const double muonMass2);

  // Two-body hadronic B decay (B0 -> K pi, Bs -> K K, B0 -> pi pi,
  // Lb -> p K, Lb -> p pi ...) under an arbitrary pair of mass hypotheses.
  bool TwoBodyHadronicFit(const std::vector<reco::TransientTrack>& tracks,
                          const double mass1, const double mass2);

  // B+ -> J/psi(-> mu+ mu-) K+, dimuon constrained to the J/psi mass.
  // tracks must be ordered {mu1, mu2, kaon}.
  bool BToJpsiKFit(const std::vector<reco::TransientTrack>& tracks,
                   const double muonMass, const double kaonMass,
                   const double jpsiMass);

  // Bs -> J/psi(-> mu+ mu-) phi(-> K+ K-), dimuon constrained to the J/psi
  // mass. tracks must be ordered {mu1, mu2, kaon1, kaon2}.
  bool BToJpsiPhiFit(const std::vector<reco::TransientTrack>& tracks,
                     const double muonMass, const double kaonMass,
                     const double jpsiMass);

  // Unconstrained dimuon vertex, used for the J/psi vertex of the
  // normalization and control channels and for the muon-pair DOCA studies.
  bool DiMuonVertexFit(const std::vector<reco::TransientTrack>& tracks,
                       const double muonMass);

  // ---- output ----
  bool                        isValid()           const { return valid_; }
  double                      getBhadronProb()    const { return vtxprob_Bhadron; }
  double                      getBhadronMass()    const { return mass_Bhadron; }
  double                      getBhadronMassErr() const { return masserr_Bhadron; }
  double                      getVtxChi2()        const { return chi2_Bhadron; }
  double                      getVtxNdof()        const { return ndof_Bhadron; }
  GlobalVector                getBhadronMomentum()const { return momentum_Bhadron; }
  GlobalPoint                 getVertexPosition() const { return position_Bhadron; }
  RefCountedKinematicParticle getBhadron()        const { return bhadron; }
  RefCountedKinematicVertex   getVertex()         const { return bVertex; }
  RefCountedKinematicTree     getBhadronTree()    const { return myTree_B; }
  RefCountedKinematicTree     getJpsiTree()       const { return myTree_Jpsi; }

  // Refitted daughters, in the order the transient tracks were supplied.
  const std::vector<RefCountedKinematicParticle>& getDaughters() const { return daughters_; }

  // 2x2 transverse covariance of the fitted decay vertex, in the form
  // expected by BMMAnalyzer::CalculateCtErr*.
  TMatrix getVertexCovariance2D() const;

private:
  // Shared tail of every fit: unpack the tree into particle / vertex /
  // daughters and compute the summary quantities. Returns false if the tree
  // or the decay vertex is not usable.
  bool harvest(RefCountedKinematicTree& tree, size_t nDaughters);
  void reset();

  bool                                     valid_;
  double                                   vtxprob_Bhadron;
  double                                   mass_Bhadron;
  double                                   masserr_Bhadron;
  double                                   chi2_Bhadron;
  double                                   ndof_Bhadron;
  GlobalVector                             momentum_Bhadron;
  GlobalPoint                              position_Bhadron;
  RefCountedKinematicParticle              bhadron;
  RefCountedKinematicVertex                bVertex;
  RefCountedKinematicTree                  myTree_B;
  RefCountedKinematicTree                  myTree_Jpsi;
  std::vector<RefCountedKinematicParticle> daughters_;

  // Insignificant mass sigma, to keep the covariance matrix non-singular.
  static constexpr float kMassSigma = 1.e-10;
  static constexpr float kChiStart  = 0.;
  static constexpr float kNdfStart  = 0.;
};
#endif
