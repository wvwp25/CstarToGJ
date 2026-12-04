import FWCore.ParameterSet.Config as cms

from Configuration.Generator.Pythia8CommonSettings_cfi import *
from Configuration.Generator.Pythia8CUEP8M1Settings_cfi import *

generator = cms.EDFilter("Pythia8GeneratorFilter",
    comEnergy = cms.double(13000.0),
    crossSection = cms.untracked.double(1.0),
    filterEfficiency = cms.untracked.double(1.0),
    maxEventsToPrint = cms.untracked.int32(0),
    pythiaHepMCVerbosity = cms.untracked.bool(False),
    pythiaPylistVerbosity = cms.untracked.int32(0),
    PythiaParameters = cms.PSet(
        pythia8CommonSettingsBlock,
        pythia8CUEP8M1SettingsBlock,
        processParameters = cms.vstring(
            'ExcitedFermion:cg2cStar = on',
            '4000004:m0 = 1400.',
            'ExcitedFermion:qq2cStarq = on',
            '4000004:onMode = on',
            'Init:showOneParticleData = 4000004',
            'ExcitedFermion:Lambda = 1400.',
            'ExcitedFermion:coupFprime = 0.1',
            'ExcitedFermion:coupF = 0.1',
            'ExcitedFermion:coupFcol = 0.1'
        ),
        parameterSets = cms.vstring(
            'pythia8CommonSettings',
            'pythia8CUEP8M1Settings',
            'processParameters',
        )
    )
)
from FWCore.ParameterSet.VarParsing import VarParsing

options = VarParsing("analysis")
options.maxEvents = 10000
options.parseArguments()

process = cms.Process("CSTAR")
process.source = cms.Source("EmptySource")
process.maxEvents = cms.untracked.PSet(
    input=cms.untracked.int32(options.maxEvents)
)

process.RandomNumberGeneratorService = cms.Service(
    "RandomNumberGeneratorService",
    generator=cms.PSet(initialSeed=cms.untracked.uint32(12345)),
)

process.generator = generator
process.generation = cms.Path(process.generator)
