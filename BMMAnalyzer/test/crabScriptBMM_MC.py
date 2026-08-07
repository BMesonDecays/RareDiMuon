#!/usr/bin/env python3
from CRABClient.UserUtilities import config
from CRABAPI.RawCommand import crabCommand

config = config()

###############################################################################
# General
###############################################################################

config.section_('General')
config.General.requestName = 'BdToMuMu_BMuonFilter_PreEE'
config.General.workArea    = 'BdToMuMu_BMuonFilter_PreEE'
config.General.transferOutputs = True
config.General.transferLogs    = False

###############################################################################
# JobType
###############################################################################

config.section_('JobType')
config.JobType.pluginName = 'Analysis'
config.JobType.psetName = '/eos/home-a/almuhamm/01.MuonTech/WorkArea_BPhysics/CMSSW_15_1_2/src/RareDiMuon/BMMAnalyzer/test/bmmConfiguration.py'
config.JobType.outputFiles = ['output.root']
config.JobType.allowUndistributedCMSSW = True
config.JobType.maxMemoryMB = 2900

###############################################################################
# Data
###############################################################################

config.section_('Data')

config.Data.inputDataset = '/BdToMuMu_BMuonFilter_SoftQCDnonD_TuneCP5_13p6TeV_pythia8-evtgen/Run3Summer22EEMiniAODv3-124X_mcRun3_2022_realistic_postEE_v1-v2/MINIAODSIM'

config.Data.unitsPerJob = 7000
config.Data.totalUnits  = 70000000
config.Data.splitting   = 'EventAwareLumiBased'

config.Data.outLFNDirBase = '/store/user/almuhamm/MuSampleSharedDirectory/BPHCentralSampleCrab'
config.Data.publication   = False

###############################################################################
# Site
###############################################################################

config.section_('Site')
config.Site.storageSite = 'T3_CH_CERNBOX'
