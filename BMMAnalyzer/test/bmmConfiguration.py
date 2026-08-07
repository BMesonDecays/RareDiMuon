"""
Ntuple production for the B0 -> mu+ mu- analysis, MINIAOD.

    cmsRun bmmConfiguration.py nEvents=10000 outputFile=bmm_mc.root
    cmsRun bmmConfiguration.py isMC=0 globalTag=<data GT> outputFile=bmm_data.root

The module reads MINIAOD directly: slimmedMuons, packedPFCandidates,
lostTracks, offlineSlimmedPrimaryVertices, prunedGenParticles and
slimmedPatTrigger. No PAT re-running is needed, so none of the AOD-era
patMuonsWithTrigger / muonMatch / calo-geometry setup appears here.
"""

import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing

options = VarParsing("analysis")
options.register("nEvents", -1, VarParsing.multiplicity.singleton,
                 VarParsing.varType.int, "Number of events to process")
options.register("isMC", 1, VarParsing.multiplicity.singleton,
                 VarParsing.varType.int, "1 for simulation, 0 for data")
options.register("globalTag", "", VarParsing.multiplicity.singleton,
                 VarParsing.varType.string, "Override the global tag")
options.parseArguments()

isMC = bool(options.isMC)

process = cms.Process("B0MUMU")

process.load("Configuration.StandardSequences.MagneticField_cff")
process.load("Configuration.Geometry.GeometryRecoDB_cff")
process.load("Configuration.StandardSequences.Services_cff")
process.load("SimGeneral.HepPDTESSource.pythiapdt_cfi")
process.load("FWCore.MessageService.MessageLogger_cfi")
process.load("TrackingTools.TransientTrack.TransientTrackBuilder_cfi")
process.load("Configuration.StandardSequences.FrontierConditions_GlobalTag_cff")

from Configuration.AlCa.GlobalTag import GlobalTag
if options.globalTag:
    _gt = options.globalTag
else:
    _gt = "auto:run3_mc_FULL" if isMC else "auto:run3_data"
process.GlobalTag = GlobalTag(process.GlobalTag, _gt, "")

process.MessageLogger.cerr.threshold = "WARNING"
process.MessageLogger.cerr.FwkReport.reportEvery = 1000

process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(options.nEvents))

process.source = cms.Source(
    "PoolSource",
    fileNames=cms.untracked.vstring(
        "root://cms-xrd-global.cern.ch//store/mc/Run3Summer22EEMiniAODv3/"
        "BdToMuMu_BMuonFilter_SoftQCDnonD_TuneCP5_13p6TeV_pythia8-evtgen/MINIAODSIM/"
        "124X_mcRun3_2022_realistic_postEE_v1-v2/2810000/"
        "0b407785-a98c-44e9-b1d2-a7d6c009aff9.root"
    ),
)

# ---------------------------------------------------------------------------
#  Trigger paths.
#
#  Base names only, without the _v suffix: the analyzer resolves the version
#  present in each event's menu. One decision branch, one prescale branch and
#  one per-muon match vector is booked per entry, so keep the list to what the
#  analysis actually uses.
#
#  DoubleMu4_3_LowMass is the Run 3 workhorse for B -> mu mu; the Jpsi paths
#  serve the B+ -> J/psi K+ normalization and Bs -> J/psi phi control samples.
# ---------------------------------------------------------------------------
triggerPaths = [
    "HLT_DoubleMu4_3_LowMass",
    "HLT_DoubleMu4_LowMass_Displaced",
    "HLT_DoubleMu4_3_Bs",
    "HLT_DoubleMu4_3_Jpsi",
    "HLT_DoubleMu4_Jpsi_Displaced",
    "HLT_DoubleMu4_Jpsi_NoVertexing",
    "HLT_DoubleMu4_JpsiTrk_Displaced",
    "HLT_DoubleMu4_JpsiTrkTrk_Displaced",
    "HLT_Mu4_L1DoubleMu",
]

process.bmmAnalysis = cms.EDAnalyzer(
    "BMMAnalyzer",
    isMCstudy=cms.bool(isMC),
    isMINIAOD=cms.bool(True),
    verbose=cms.bool(False),
    outputFile=cms.untracked.string(options.outputFile),

    # ---- MINIAOD collections ----
    genParticlesLabel=cms.InputTag("prunedGenParticles"),
    MuonTag=cms.InputTag("slimmedMuons"),
    pfCandTag=cms.InputTag("packedPFCandidates"),
    lostTrackTag=cms.InputTag("lostTracks"),
    PUInfo=cms.InputTag("slimmedAddPileupInfo"),
    vertexBeamSpot=cms.InputTag("offlineBeamSpot"),
    primaryvertex=cms.InputTag("offlineSlimmedPrimaryVertices"),
    triggerbits=cms.InputTag("TriggerResults", "", "HLT"),
    triggerobjects=cms.InputTag("slimmedPatTrigger"),
    triggerPrescales=cms.InputTag("patTrigger"),
    HLTprocess=cms.untracked.string("HLT"),
    triggerPaths=cms.vstring(triggerPaths),

    # ---- muon preselection ----
    MuonPtCut=cms.double(2.0),
    MuonEtaCut=cms.double(2.4),
    muMVACut=cms.double(0.83),

    # ---- dimuon candidate ----
    # The window spans the B0 and Bs peaks with sidebands wide enough to
    # constrain the combinatorial shape, and reaches down to the J/psi so the
    # normalization and control channels are built from the same candidates.
    MinDimuonMass=cms.double(2.8),
    MaxDimuonMass=cms.double(6.0),
    DimuonVtxProbCut=cms.double(0.005),

    # ---- resonances ----
    JpsiMassWindowBeforeFit=cms.double(0.150),
    JpsiMassWindowAfterFit=cms.double(0.150),
    JpsiPtCut=cms.double(6.0),
    PhiMassWindowBeforeFit=cms.double(0.030),
    PhiMassWindowAfterFit=cms.double(0.020),

    # ---- tracks ----
    KaonTrackPtCut=cms.double(0.7),
    HadronTrackPtCut=cms.double(1.0),
    HadronPairPtCut=cms.double(5.0),
    TrackIsoCone=cms.double(0.7),

    # ---- B mass windows before the fit ----
    BdLowerMassCutBeforeFit=cms.double(4.9),
    BdUpperMassCutBeforeFit=cms.double(6.0),
    BsLowerMassCutBeforeFit=cms.double(4.9),
    BsUpperMassCutBeforeFit=cms.double(6.0),
    BuLowerMassCutBeforeFit=cms.double(4.8),
    BuUpperMassCutBeforeFit=cms.double(6.0),

    # ---- which candidate blocks to build ----
    doNormalizationChannel=cms.bool(True),
    doControlChannel=cms.bool(True),
    doHadronicCandidates=cms.bool(True),

    # ---- PDG masses ----
    BdPDGMass=cms.double(5.27972),
    BpPDGMass=cms.double(5.27941),
    BsPDGMass=cms.double(5.36692),
    LbPDGMass=cms.double(5.61960),

    # ---- Run3 soft-muon MVA (RareDiMuon/run3mvaid) ----
    xgboost_models=cms.vstring(),
    xgboost_variable_names=cms.vstring(),
)

xgboost_models = [
    ("Run2022-20231030-1731-Event0", "run3muonmva"),
]
for model, varname in xgboost_models:
    process.bmmAnalysis.xgboost_models.append(model)
    process.bmmAnalysis.xgboost_variable_names.append(varname)

process.ntup = cms.Path(process.bmmAnalysis)
process.schedule = cms.Schedule(process.ntup)
