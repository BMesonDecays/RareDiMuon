#include "RareDiMuon/BMMAnalyzer/interface/KinematicConstrainedFit.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/Framework/interface/ESHandle.h"
#include "DataFormats/Common/interface/Handle.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include <TMath.h>

using namespace reco;
using namespace edm;
using namespace std;

// Mass constraints are set to the PDG values fed in by the caller, not to
// values derived from the reconstructed four-momenta, which carry the
// tracking resolution into the constraint  - Szymon

KinematicConstrainedFit::KinematicConstrainedFit() { reset(); }

void KinematicConstrainedFit::reset() {
  valid_           = false;
  vtxprob_Bhadron  = -9999999.;
  mass_Bhadron     = -9999999.;
  masserr_Bhadron  = -9999999.;
  chi2_Bhadron     = -9999999.;
  ndof_Bhadron     = -9999999.;
  momentum_Bhadron = GlobalVector(0., 0., 0.);
  position_Bhadron = GlobalPoint(0., 0., 0.);
  daughters_.clear();
}

bool KinematicConstrainedFit::harvest(RefCountedKinematicTree& tree, size_t nDaughters) {
  if (!tree) return false;
  if (tree->isEmpty()) return false;
  if (!tree->isValid()) return false;

  tree->movePointerToTheTop();
  bhadron = tree->currentParticle();
  bVertex = tree->currentDecayVertex();
  if (!bhadron) return false;
  if (!bVertex || !bVertex->vertexIsValid()) return false;

  // Collect the refitted daughters in input order. The kinematic tree keeps
  // the children in the order the particles were handed to the fitter.
  daughters_ = tree->finalStateParticles();
  if (daughters_.size() != nDaughters) {
    // The fit converged but the decay tree is not the topology we asked for.
    return false;
  }

  const KinematicState state = bhadron->currentState();
  mass_Bhadron     = state.mass();
  masserr_Bhadron  = sqrt(state.kinematicParametersError().matrix()(6, 6));
  momentum_Bhadron = state.globalMomentum();
  position_Bhadron = GlobalPoint(bVertex->position().x(),
                                 bVertex->position().y(),
                                 bVertex->position().z());
  chi2_Bhadron     = bVertex->chiSquared();
  ndof_Bhadron     = bVertex->degreesOfFreedom();
  vtxprob_Bhadron  = TMath::Prob(chi2_Bhadron, (int)ndof_Bhadron);

  myTree_B = tree;
  valid_   = true;
  return true;
}

TMatrix KinematicConstrainedFit::getVertexCovariance2D() const {
  TMatrix cova(2, 2);
  cova.IsSymmetric();
  if (!valid_ || !bVertex) return cova;
  const GlobalError unc = bVertex->error();
  cova(0, 0) = unc.cxx();
  cova(1, 1) = unc.cyy();
  cova(0, 1) = unc.cyx();
  cova(1, 0) = unc.cyx();
  return cova;
}

// ---------------------------------------------------------------------------
//  Generic unconstrained vertex fit
// ---------------------------------------------------------------------------
bool KinematicConstrainedFit::fitVertex(const std::vector<reco::TransientTrack>& tracks,
                                        const std::vector<double>& masses) {
  reset();
  if (tracks.size() < 2) return false;
  if (tracks.size() != masses.size()) return false;

  KinematicParticleFactoryFromTransientTrack pFactory;
  // The factory takes the mass sigma by non-const reference, so it needs a
  // mutable local rather than the constant itself.
  float chi     = kChiStart;
  float ndf     = kNdfStart;
  float m_sigma = kMassSigma;

  std::vector<RefCountedKinematicParticle> particles;
  particles.reserve(tracks.size());
  for (size_t i = 0; i < tracks.size(); ++i)
    particles.push_back(pFactory.particle(tracks[i], masses[i], chi, ndf, m_sigma));

  KinematicParticleVertexFitter fitter;
  RefCountedKinematicTree tree;
  try {
    tree = fitter.fit(particles);
  } catch (const std::exception& e) {
    edm::LogWarning("KinematicConstrainedFit") << "vertex fit threw: " << e.what();
    return false;
  }
  return harvest(tree, tracks.size());
}

// ---------------------------------------------------------------------------
//  B(s,d) -> mu+ mu-
// ---------------------------------------------------------------------------
bool KinematicConstrainedFit::BToMuMuFit(const std::vector<reco::TransientTrack>& tracks,
                                         const double muonMass1, const double muonMass2) {
  if (tracks.size() != 2) { reset(); return false; }
  return fitVertex(tracks, {muonMass1, muonMass2});
}

// ---------------------------------------------------------------------------
//  Two-body hadronic B decay under an arbitrary pair of mass hypotheses
// ---------------------------------------------------------------------------
bool KinematicConstrainedFit::TwoBodyHadronicFit(const std::vector<reco::TransientTrack>& tracks,
                                                 const double mass1, const double mass2) {
  if (tracks.size() != 2) { reset(); return false; }
  return fitVertex(tracks, {mass1, mass2});
}

// ---------------------------------------------------------------------------
//  Unconstrained dimuon vertex (J/psi of the normalization/control channels)
// ---------------------------------------------------------------------------
bool KinematicConstrainedFit::DiMuonVertexFit(const std::vector<reco::TransientTrack>& tracks,
                                              const double muonMass) {
  if (tracks.size() != 2) { reset(); return false; }
  const bool ok = fitVertex(tracks, {muonMass, muonMass});
  if (ok) myTree_Jpsi = myTree_B;
  return ok;
}

// ---------------------------------------------------------------------------
//  B+ -> J/psi(mu mu) K+, dimuon constrained to the J/psi mass
//
//  TwoTrackMassKinematicConstraint acts on the first two particles handed to
//  the fitter, so the muons must come first.
// ---------------------------------------------------------------------------
bool KinematicConstrainedFit::BToJpsiKFit(const std::vector<reco::TransientTrack>& tracks,
                                          const double muonMass, const double kaonMass,
                                          const double jpsiMass) {
  reset();
  if (tracks.size() != 3) return false;

  KinematicParticleFactoryFromTransientTrack pFactory;
  float chi     = kChiStart;
  float ndf     = kNdfStart;
  float m_sigma = kMassSigma;

  std::vector<RefCountedKinematicParticle> particles;
  particles.push_back(pFactory.particle(tracks[0], muonMass, chi, ndf, m_sigma));
  particles.push_back(pFactory.particle(tracks[1], muonMass, chi, ndf, m_sigma));
  particles.push_back(pFactory.particle(tracks[2], kaonMass, chi, ndf, m_sigma));

  // TwoTrackMassKinematicConstraint takes the mass by non-const reference and
  // holds on to it, so the value has to outlive the fit: it stays in this
  // scope until after kcvFitter.fit has returned.
  ParticleMass jpsiMassValue = jpsiMass;
  std::unique_ptr<MultiTrackKinematicConstraint> jpsiConstraint(
      new TwoTrackMassKinematicConstraint(jpsiMassValue));

  KinematicConstrainedVertexFitter kcvFitter;
  RefCountedKinematicTree tree;
  try {
    tree = kcvFitter.fit(particles, jpsiConstraint.get());
  } catch (const std::exception& e) {
    edm::LogWarning("KinematicConstrainedFit") << "B+ -> J/psi K fit threw: " << e.what();
    return false;
  }
  return harvest(tree, 3);
}

// ---------------------------------------------------------------------------
//  Bs -> J/psi(mu mu) phi(K K), dimuon constrained to the J/psi mass
// ---------------------------------------------------------------------------
bool KinematicConstrainedFit::BToJpsiPhiFit(const std::vector<reco::TransientTrack>& tracks,
                                            const double muonMass, const double kaonMass,
                                            const double jpsiMass) {
  reset();
  if (tracks.size() != 4) return false;

  KinematicParticleFactoryFromTransientTrack pFactory;
  float chi     = kChiStart;
  float ndf     = kNdfStart;
  float m_sigma = kMassSigma;

  std::vector<RefCountedKinematicParticle> particles;
  particles.push_back(pFactory.particle(tracks[0], muonMass, chi, ndf, m_sigma));
  particles.push_back(pFactory.particle(tracks[1], muonMass, chi, ndf, m_sigma));
  particles.push_back(pFactory.particle(tracks[2], kaonMass, chi, ndf, m_sigma));
  particles.push_back(pFactory.particle(tracks[3], kaonMass, chi, ndf, m_sigma));

  // As above: the constraint binds the mass by non-const reference, so the
  // value must stay alive for the duration of the fit.
  ParticleMass jpsiMassValue = jpsiMass;
  std::unique_ptr<MultiTrackKinematicConstraint> jpsiConstraint(
      new TwoTrackMassKinematicConstraint(jpsiMassValue));

  KinematicConstrainedVertexFitter kcvFitter;
  RefCountedKinematicTree tree;
  try {
    tree = kcvFitter.fit(particles, jpsiConstraint.get());
  } catch (const std::exception& e) {
    edm::LogWarning("KinematicConstrainedFit") << "Bs -> J/psi phi fit threw: " << e.what();
    return false;
  }
  return harvest(tree, 4);
}
