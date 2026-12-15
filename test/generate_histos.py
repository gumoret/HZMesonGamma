import ROOT
import argparse
import math
import numpy as np
import sys
from array import array
import os
#from functions_smuggler import Simplified_Workflow_Handler

#Following bools are given as input
debug         = False
verbose       = False
isBDT         = False #BDT bool
isDataBlind   = False #Bool for blind analysis

isPhiAnalysis = False # for Z -> Phi Gamma
isRhoAnalysis = False # for Z -> Rho Gamma
isKAnalysis   = False # for Z -> K*0 Gamma
isDAnalysis   = False # for Z -> D*0 Gamma

isHAnalysis   = False
isZAnalysis   = False

isWideRange = False  #bool for wide range or zoomed range

isSignalPlusControlRegion = False

#Supress the opening of many Canvas's
ROOT.gROOT.SetBatch(True)

# PARSER and INPUT #############################################################################################
p = argparse.ArgumentParser(description='Select rootfile to plot')
p.add_argument("runningOnData_option", help="Type <<signal>> for signal, <<data>> for data")
p.add_argument('boson_channel', help='type <<H>> or <<Z>>')
p.add_argument('meson_channel', help='type <<rho>> or <<phi>> or <<K>> or <<D>>')
p.add_argument('region_option', help='Type <<SR>> for Signal Region, <<CR>> for Control Region') #flag for bkg estimation
p.add_argument('blind_option', help='Type <<blind>> for blind analysis, <<unblind>> for unblinded analysis') #flag for blindness
p.add_argument('isBDT_option', help='Type <<preselection>> or <<BDT>>') #flag for loose selection or tight selection (from BDT output)
p.add_argument('rootfile_name', help='Type rootfile name')
p.add_argument('outputfile_name', help='Provide output file name')
args = p.parse_args()


fInput = ROOT.TFile(args.rootfile_name)
output_filename = args.outputfile_name

if not fInput or fInput.IsZombie():
    raise RuntimeError("Cannot open input ROOT file")

# Identify input format
isHrareInput = bool(fInput.Get("events"))

if isHrareInput:
    mytree = fInput.Get("events")
    h_Events = None
    print("Input format: Hrare")
else:
    mytree = fInput.Get("tree_output")
    h_Events = fInput.Get("nEvents")
    print("Input format: HZMesonGamma")

if not mytree:
    raise RuntimeError("Input TTree not found")

if args.runningOnData_option == "signal": runningOnData = False
elif args.runningOnData_option == "data": runningOnData = True

if args.boson_channel == "H": 
    isHAnalysis = True
    print("Boson: Higgs")  
elif args.boson_channel == "Z":
    isZAnalysis = True
    print("Boson: Z")
if args.meson_channel == "phi":
    isPhiAnalysis = True
    print("Meson: phi") 
if args.meson_channel == "rho": 
    isRhoAnalysis = True
    print("Meson: rho") 
if args.meson_channel == "K": 
    isKAnalysis = True
    print("Meson: K*0") 
if args.meson_channel == "D": 
    isDAnalysis = True
    print("Meson: D*0") 

CRFlag = args.region_option
if CRFlag == "SR": print("Processing the signal region")
if CRFlag == "CR": print("Processing the control region")

if args.blind_option == "blind": isDataBlind = True
if args.blind_option == "unblind": isDataBlind = False

if args.isBDT_option == "BDT" or args.isBDT_option == "BDT_cat0" or args.isBDT_option == "BDT_cat1":
    isBDT = True
    fInputBDT = ROOT.TFile("MVA/BDToutput.root","READ")
    BDTtree = fInputBDT.Get("BDTtree")
    BDTtree.GetEntry(0)

if args.isBDT_option == "BDT":
    BDT_OUT = BDTtree._BDT_output #0.6
    print("BDT_OUT = ",BDT_OUT)
    fInputBDT.Close()
    
if args.isBDT_option == "BDT_cat0":
    BDT_T0 = BDTtree._BDT_cat0
    print("BDT_T0 = ",BDT_T0)
    fInputBDT.Close()

if args.isBDT_option == "BDT_cat1":
    BDT_T1 = BDTtree._BDT_cat1
    BDT_T0 = BDTtree._BDT_cat0
    print("BDT_T1 = ",BDT_T1)
    print("BDT_T0 = ",BDT_T0)
    fInputBDT.Close()

print("Category = ", args.isBDT_option)
print("-----------------------------------------------")

################################################################################################################
#myWF = Simplified_Workflow_Handler("Signal","Data",isBDT,isD0=isDAnalysis,isH=isHAnalysis)
if not isHrareInput or isBDT:
    from functions_smuggler import Simplified_Workflow_Handler

    myWF = Simplified_Workflow_Handler(
        "Signal", "Data", isBDT,
        isD0=isDAnalysis,
        isH=isHAnalysis
    )



# Normalization for legacy RDF input
if not isHrareInput:

    luminosity = 108.95

    if isPhiAnalysis:
        if isZAnalysis:
            normalization_weight = (1./h_Events.GetBinContent(1)) * (2027000./0.033662) * 0.49
        if isHAnalysis:
            normalization_weight = (1./h_Events.GetBinContent(1)) * 54700 * 0.49

    if isRhoAnalysis:
        if isZAnalysis:
            normalization_weight = (1./h_Events.GetBinContent(1)) * (2027000./0.033662)
        if isHAnalysis:
            normalization_weight = (1./h_Events.GetBinContent(1)) * 54700

    if isKAnalysis:
        normalization_weight = (1./h_Events.GetBinContent(1)) * 54700 * 0.667 * 2

    if isDAnalysis:
        normalization_weight = (1./h_Events.GetBinContent(1)) * 54700 * 0.04 * 2
 

#HISTOS ###########################################################################################################
histo_map = dict()
list_histos = ["h_bosonMass", "h_mesonMass", "h_firstTrkPt", "h_secondTrkPt", "h_firstTrkEta", "h_secondTrkEta", 
               "h_firstTrkPhi", "h_secondTrkPhi", "h_mesonPt", "h_mesonEta", "h_trksDeltaR","h_mesonIsoCh", "h_mesonIsoNeu",
               "h_photonEnergy", "h_photonEta","h_nMuons","h_nElectrons","h_mesonGammaDeltaPhi", "h_cosTheta", 
               "h_lxy", "h_slxy", "h_sipPV", "h_sipBS",  
               "h_efficiency"]
if isDAnalysis:
    list_histos.extend([
        "h_cosAlphaXY",
        "h_cosAlphaXY_pos",
        "h_cosAlphaXY_neg"
    ])



if isZAnalysis and not runningOnData: histo_map[list_histos[0]]   = ROOT.TH1F(list_histos[0],"M_{Z}", 11, 85., 96.)
if isZAnalysis and runningOnData: histo_map[list_histos[0]]   = ROOT.TH1F(list_histos[0],"M_{Z}", 30, 75., 105.)
if isHAnalysis and not runningOnData:
    histo_map[list_histos[0]] = ROOT.TH1F(list_histos[0],"M_{H}", 120, 110, 140)
    #else: histo_map[list_histos[0]] = ROOT.TH1F(list_histos[0],"M_{H}", 150, 120, 130)
if isHAnalysis and runningOnData: histo_map[list_histos[0]] = ROOT.TH1F(list_histos[0],"M_{H}", 30, 110., 140.)
if isPhiAnalysis: histo_map[list_histos[1]] = ROOT.TH1F(list_histos[1],"M_{meson}", 100, 1., 1.04) 
if isRhoAnalysis: histo_map[list_histos[1]] = ROOT.TH1F(list_histos[1],"M_{meson}", 100, 0.55, 1.)
if isKAnalysis: histo_map[list_histos[1]]   = ROOT.TH1F(list_histos[1],"M_{meson}", 100, 0.8, 0.99)
elif isDAnalysis: histo_map[list_histos[1]]   = ROOT.TH1F(list_histos[1],"M_{meson}", 100, 1.79, 1.93) 
histo_map[list_histos[2]]  = ROOT.TH1F(list_histos[2],"p_{T} of the 1st track", 100, 0.,70.)
histo_map[list_histos[3]]  = ROOT.TH1F(list_histos[3],"p_{T} of the 2nd track", 100, 0.,70.)
histo_map[list_histos[4]]  = ROOT.TH1F(list_histos[4],"#eta of the 1st track", 100, -2.5,2.5)
histo_map[list_histos[5]]  = ROOT.TH1F(list_histos[5],"#eta of the 2nd track", 100, -2.5,2.5)
histo_map[list_histos[6]]  = ROOT.TH1F(list_histos[6],"#phi of the 1st track", 100, -math.pi, math.pi)
histo_map[list_histos[7]]  = ROOT.TH1F(list_histos[7],"#phi of the 2nd track", 100, -math.pi, math.pi)
histo_map[list_histos[8]]  = ROOT.TH1F(list_histos[8],"p_{T} of the meson", 100, 0.,140.)
histo_map[list_histos[9]]  = ROOT.TH1F(list_histos[9],"#eta_{meson}", 100, -2.5,2.5)
if isDAnalysis:  histo_map[list_histos[10]] = ROOT.TH1F(list_histos[10],"#Delta R_{meson}", 100, 0.,0.15)
else: histo_map[list_histos[10]] = ROOT.TH1F(list_histos[10],"#Delta R_{meson}", 100, 0.,0.07)
if isHAnalysis: histo_map[list_histos[11]] = ROOT.TH1F(list_histos[11],"Iso_ch of the meson", 100, 0.95, 1.)
else:  histo_map[list_histos[11]] = ROOT.TH1F(list_histos[11],"Iso_ch of the meson", 100, 0.9, 1.)
histo_map[list_histos[12]] = ROOT.TH1F(list_histos[12],"Iso_neu of the meson", 100, 0.75, 1.)
histo_map[list_histos[13]] = ROOT.TH1F(list_histos[13],"E_{T} of the #gamma", 100, 0., 250.)
histo_map[list_histos[14]] = ROOT.TH1F(list_histos[14],"#eta_{#gamma}", 100, -2.5,2.5)
histo_map[list_histos[15]] = ROOT.TH1F(list_histos[15],"n. of muons", 6, -0.5, 5.5)
histo_map[list_histos[16]] = ROOT.TH1F(list_histos[16],"n. of electrons", 5, -0.5, 5.5)
histo_map[list_histos[17]] = ROOT.TH1F(list_histos[17],"#Delta#phi between meson and photon", 100, -math.pi, math.pi)
histo_map[list_histos[18]] = ROOT.TH1F(list_histos[18],"#Cos angle between track and meson", 100, -1., 1.)

histo_map[list_histos[19]] = ROOT.TH1F(list_histos[19],"l_{xy}", 100, 0., 1.5)
histo_map[list_histos[20]] = ROOT.TH1F(list_histos[20],"sl_{xy}", 100, 0., 10.)
histo_map[list_histos[21]] = ROOT.TH1F(list_histos[21],"sipPV", 100, 0., 5.)
histo_map[list_histos[22]] = ROOT.TH1F(list_histos[22],"sipBS", 100, 0., 70.)

if isDAnalysis:
    histo_map["h_cosAlphaXY"] = ROOT.TH1F("h_cosAlphaXY", "Pointing angle cosine",100,-1.,1.000001)
    histo_map["h_cosAlphaXY_pos"] = ROOT.TH1F("h_cosAlphaXY_pos", "Positive pointing angle cosine",100, 0.99, 1.000001)
    histo_map["h_cosAlphaXY_neg"] = ROOT.TH1F("h_cosAlphaXY_neg", "Negative pointing angle cosine",100, -1., -0.99)
#histo_map[list_histos[16]] = ROOT.TH1F(list_histos[16],"Meson mass reco - Meson mass gen", 100, -0.02, 0.02)


#if isDAnalysis:
if not isBDT: histo_map[list_histos[23]] = ROOT.TH1F(list_histos[23],"Efficiency steps", 5, 0., 5.)
else: histo_map[list_histos[23]] = ROOT.TH1F(list_histos[23],"Efficiency steps", 6, 0., 6.)
#else:
    #if not isBDT: histo_map[list_histos[21]] = ROOT.TH1F(list_histos[17],"Efficiency steps", 5, 0., 5.)
    #else: histo_map[list_histos[21]] = ROOT.TH1F(list_histos[17],"Efficiency steps", 6, 0., 6.)

#CREATE OUTPUT ROOTFILE ############################################################################################
fOut = ROOT.TFile(output_filename,"RECREATE")
fOut.cd()

#Variables to go in the output tree 
_bosonMass    = np.zeros(1, dtype=float)  
_mesonMass    = np.zeros(1, dtype=float)
_firstTrkPt   = np.zeros(1, dtype=float)
_secondTrkPt  = np.zeros(1, dtype=float)
_firstTrkEta  = np.zeros(1, dtype=float)  
_secondTrkEta = np.zeros(1, dtype=float)
_mesonPt      = np.zeros(1, dtype=float)
_mesonEta     = np.zeros(1, dtype=float)  
_mesonIsoCh   = np.zeros(1, dtype=float)
_mesonIsoNeu  = np.zeros(1, dtype=float)
_photonEt     = np.zeros(1, dtype=float)
_photonEta    = np.zeros(1, dtype=float)  
_photonEt     = np.zeros(1, dtype=float)
_photonEta    = np.zeros(1, dtype=float) 
_trksDeltaR   = np.zeros(1, dtype=float)
_eventWeight  = np.zeros(1, dtype=float)
_lxy          = np.zeros(1, dtype=float)
_slxy         = np.zeros(1, dtype=float)
_sipPV        = np.zeros(1, dtype=float)
_sipBS        = np.zeros(1, dtype=float)
_mesonGammaDeltaPhi = np.zeros(1, dtype=float)
_cosTheta     = np.zeros(1, dtype=float)
_cosAlphaXY   = np.zeros(1, dtype=float)

#output tree
tree_output = ROOT.TTree('tree_output','tree_output')
tree_output.SetDirectory(fOut)
tree_output.SetAutoSave(0)
tree_output.SetAutoFlush(0)

tree_output.Branch('bosonMass',_bosonMass,'_bosonMass/D')
tree_output.Branch('mesonMass',_mesonMass,'_MesonMass/D')
tree_output.Branch('firstTrkPt',_firstTrkPt,'_firstTrkPt/D')
tree_output.Branch('secondTrkPt',_secondTrkPt,'_secondTrkPt/D')
tree_output.Branch('firstTrkEta',_firstTrkEta,'_firstTrkEta/D')
tree_output.Branch('secondTrkEta',_secondTrkEta,'_secondTrkEta/D')
tree_output.Branch('mesonPt',_mesonPt,'_mesonPt/D')
tree_output.Branch('mesonEta',_mesonEta,'_mesonEta/D')
tree_output.Branch('mesonIsoCh',_mesonIsoCh,'_mesonIsoCh/D')
tree_output.Branch('mesonIsoNeu',_mesonIsoNeu,'_mesonIsoNeu/D')
tree_output.Branch('photonEt',_photonEt,'_photonEt/D')
tree_output.Branch('photonEta',_photonEta,'_photonEta/D')
tree_output.Branch('trksDeltaR',_trksDeltaR,'_trksDeltaR/D')
tree_output.Branch('eventWeight',_eventWeight,'_eventWeight/D')
tree_output.Branch('lxy',_lxy,'_lxy/D')
tree_output.Branch('slxy',_slxy,'_slxy/D')
tree_output.Branch('sipPV',_sipPV,'_sipPV/D')
tree_output.Branch('sipBS',_sipBS,'_sipBS/D')
tree_output.Branch('mesonGammaDeltaPhi',_mesonGammaDeltaPhi,'_mesonGammaDeltaPhi/D')
tree_output.Branch('cosTheta',_cosTheta,'_cosTheta/D')
tree_output.Branch('cosAlphaXY',_cosAlphaXY,'_cosAlphaXY/D')
#tree_output.Branch('cosTheta_trk2',_cosTheta_trk2,'_cosTheta_trk2/D')


#------------- counters -----------------
#nEventsMesonAnalysis  = 0
nEventsOverLeptonVeto = 0
nEventsOverDiPhotonVeto   = 0
nEventsAfterRegionDefiner = 0
nEventsInBosonMassRange   = 0
nEventsOverCuts           = 0
nEventsLeftSB             = 0
nEventsRightSB            = 0
nHmatched                 = 0
nMesonMatched             = 0
nTightSelection           = 0


#EVENTS LOOP ########################################################################################################
nentries = mytree.GetEntriesFast()
for jentry in range(nentries):
    ientry = mytree.LoadTree(jentry)
    if ientry < 0:
        break
    nb = mytree.GetEntry(jentry)
    if nb <= 0:
        print("nb < 0")
        continue

    if debug: print("Processing EVENT n.",jentry+1, " ...")

        # Retrieve variables from the tree
    if isHrareInput:

        if not (isHAnalysis and isPhiAnalysis):
            raise NotImplementedError("Hrare input currently validated only for HPhi")

        mesonIdx  = int(mytree.index_pair[0])
        photonIdx = int(mytree.index_pair[1])

        # Boson
        bosonMass = mytree.HCandMass

        # Meson
        mesonMass   = mytree.goodMeson_mass[mesonIdx]
        mesonPt     = mytree.meson_pt
        mesonEta    = mytree.goodMeson_eta[mesonIdx]
        mesonIsoCh  = mytree.meson_iso
        mesonIsoNeu = mytree.meson_isoNeuHad

        # Photon
        photonEt  = mytree.photon_pt
        photonEta = mytree.goodPhotons_eta[photonIdx]

        # Meson tracks
        trk1 = (
            mytree.goodMeson_trk1_pt[mesonIdx],
            mytree.goodMeson_trk1_eta[mesonIdx],
            mytree.goodMeson_trk1_phi[mesonIdx],
            0.4937
        )

        trk2 = (
            mytree.goodMeson_trk2_pt[mesonIdx],
            mytree.goodMeson_trk2_eta[mesonIdx],
            mytree.goodMeson_trk2_phi[mesonIdx],
            0.4937
        )

        # Order tracks by descending pT
        if trk1[0] <= trk2[0]:
            trk1, trk2 = trk2, trk1

        firstTrkPt, firstTrkEta, firstTrkPhi, firstTrkMass = trk1
        secondTrkPt, secondTrkEta, secondTrkPhi, secondTrkMass = trk2

        mesonGammaDeltaPhi = (
            mytree.goodMeson_phi[mesonIdx]
            - mytree.goodPhotons_phi[photonIdx]
        )

        # Lepton veto already applied in Hrare
        nElectrons = 0
        nMuons     = 0

        # D0-specific variables not used for Phi
        lxy        = 0.
        slxy       = 0.
        sipPV      = 0.
        sipBS      = 0.
        cosAlphaXY = 0.

    else:

        # Legacy RDF input
        bosonMass    = mytree.H_mass
        mesonMass    = mytree.bestMeson_mass
        firstTrkPt   = mytree.firstTrk_pt
        secondTrkPt  = mytree.secondTrk_pt
        firstTrkEta  = mytree.firstTrk_eta
        secondTrkEta = mytree.secondTrk_eta
        firstTrkPhi  = mytree.firstTrk_phi
        secondTrkPhi = mytree.secondTrk_phi
        firstTrkMass = mytree.firstTrk_mass
        secondTrkMass = mytree.secondTrk_mass

        mesonPt      = mytree.bestMeson_pt
        mesonEta     = mytree.bestMeson_eta
        photonEt     = mytree.bestPhoton_pt
        photonEta    = mytree.bestPhoton_eta
        mesonIsoCh   = mytree.isoMeson
        mesonIsoNeu  = mytree.isoMesonNeu

        nElectrons   = mytree.nElectrons20
        nMuons       = mytree.nMuons20

        lxy          = mytree.d0_lxy
        slxy         = mytree.d0_slxy
        sipPV        = mytree.d0_sipPV
        sipBS        = mytree.d0_sipBS

        mesonGammaDeltaPhi = (
            mytree.bestMeson_phi - mytree.bestPhoton_phi
        )

        cosAlphaXY = mytree.d0_cosAlphaXY if isDAnalysis else 0.

    # Track angular separation (common to both inputs)
    trksDeltaPhi = abs(firstTrkPhi - secondTrkPhi)

    if trksDeltaPhi > math.pi:
        trksDeltaPhi = 6.28 - trksDeltaPhi

    trksDeltaR = math.sqrt(
        (firstTrkEta - secondTrkEta)**2 + trksDeltaPhi**2
    )
    
    #Define Control and Signal regions: ------------------------------------------
    if not isSignalPlusControlRegion and not isHrareInput:
        if isPhiAnalysis: 
            #if CRFlag == "SR" and not (mesonMass > 1.008 and mesonMass < 1.032): continue
            #if CRFlag == "CR" and (mesonMass > 1.008 and mesonMass < 1.032): continue
            cut_low_bin  = histo_map["h_mesonMass"].FindBin(1.008)
            cut_high_bin = histo_map["h_mesonMass"].FindBin(1.032)
            b = histo_map["h_mesonMass"].FindBin(mesonMass)
            if CRFlag == "SR" and not ( b >= cut_low_bin and b <= cut_high_bin): continue
            if CRFlag == "CR" and (b >= cut_low_bin and b <= cut_high_bin): continue

        if isRhoAnalysis:
            #if CRFlag == "SR" and not (mesonMass > 0.62 and mesonMass < 0.92): continue
            #if CRFlag == "CR" and (mesonMass > 0.62 and mesonMass < 0.92): continue
            cut_low_bin  = histo_map["h_mesonMass"].FindBin(0.62)
            cut_high_bin = histo_map["h_mesonMass"].FindBin(0.92)
            b = histo_map["h_mesonMass"].FindBin(mesonMass)
            if CRFlag == "SR" and not ( b >= cut_low_bin and b <= cut_high_bin): continue
            if CRFlag == "CR" and (b >= cut_low_bin and b <= cut_high_bin): continue

        if isKAnalysis:
            #if CRFlag == "SR" and not (mesonMass > 0.842 and mesonMass < 0.942): continue
            #if CRFlag == "CR" and (mesonMass > 0.842 and mesonMass < 0.942): continue
            cut_low_bin  = histo_map["h_mesonMass"].FindBin(0.842)
            cut_high_bin = histo_map["h_mesonMass"].FindBin(0.942)
            b = histo_map["h_mesonMass"].FindBin(mesonMass)
            if CRFlag == "SR" and not ( b >= cut_low_bin and b <= cut_high_bin): continue
            if CRFlag == "CR" and (b >= cut_low_bin and b <= cut_high_bin): continue

        if isDAnalysis:
            cut_low_bin  = histo_map["h_mesonMass"].FindBin(1.82)
            cut_high_bin = histo_map["h_mesonMass"].FindBin(1.90)
            b = histo_map["h_mesonMass"].FindBin(mesonMass)
            if CRFlag == "SR" and not ( b >= cut_low_bin and b <= cut_high_bin): continue
            if CRFlag == "CR" and (b >= cut_low_bin and b <= cut_high_bin): continue

        nEventsAfterRegionDefiner+=1
        
    elif isHrareInput:
        nEventsAfterRegionDefiner += 1

    
    # NORMALIZATION for MC
    if not runningOnData:

        if isHrareInput:
            eventWeight = mytree.w_allSF * mytree.lumiIntegrated

        else:
            PUWeight = mytree.PUWeight
            weight_sign = mytree.MC_Weight / abs(mytree.MC_Weight)
            photonSF, photonSF_err = myWF.get_photon_scale(photonEt, photonEta)

            eventWeight = (
                luminosity * normalization_weight
                * weight_sign * PUWeight * photonSF
            )

    else:
        eventWeight = 1.

    # Lepton veto (already applied in Hrare)
    if not isHrareInput:
        if nElectrons > 0: continue
        if nMuons > 0: continue

    nEventsOverLeptonVeto += 1

    #-------------- n events in the sidebands -----------------------------
    if isHAnalysis:
        if (bosonMass < 110. or bosonMass > 140.): continue
    if isZAnalysis:
        if (bosonMass < 75. or bosonMass > 105.): continue
    nEventsInBosonMassRange+=1


    #--------------polarization angle calculation--------------------------
    trk1 = ROOT.TLorentzVector()
    trk2 = ROOT.TLorentzVector()

    trk1.SetPtEtaPhiM(firstTrkPt, firstTrkEta, firstTrkPhi, firstTrkMass)
    trk2.SetPtEtaPhiM(secondTrkPt, secondTrkEta, secondTrkPhi, secondTrkMass)

    meson = trk1 + trk2

    if abs(firstTrkPhi) < abs(secondTrkPhi): chosenTrack = trk1
    else: chosenTrack = trk2

    chosenTrack_boosted = ROOT.TLorentzVector(chosenTrack)

    #boost in the meson frame
    boost = meson.BoostVector()
    chosenTrack_boosted.Boost(-boost)

    cosTheta = math.cos(meson.Vect().Angle(chosenTrack_boosted.Vect()))
   
    #ISO CH CUT
    if isHAnalysis:
        if mesonIsoCh < 0.981: continue

    #Lxy CUT
    if isHAnalysis and not isBDT and isDAnalysis:
        if lxy < 0.15: continue

    #TIGHT SELECTION from BDT output -------------------------------------------------  
    if isBDT:
        BDT_out = myWF.get_BDT_output(
            cosTheta=cosTheta,
            mesonPt=mesonPt,
            bosonMass=bosonMass,
            mesonEta=mesonEta,
            photonEt=photonEt,
            lxy=lxy,
            mesonIsoCh=mesonIsoCh,
            mesonGammaDeltaPhi=mesonGammaDeltaPhi
        )
        #histo_map["h_BDT_out"].Fill(BDT_out)

        #if debug: print("BDT value before selection = ", BDT_out)
        if args.isBDT_option == "BDT":
            if BDT_out < BDT_OUT: #Cut on BDT output
                if debug: print("BDT cut NOT passed")
                continue
        
        if args.isBDT_option == "BDT_cat0":
            if BDT_out < BDT_T0:
                if debug: print("BDT cut NOT passed")
                continue
        
        if args.isBDT_option == "BDT_cat1":
            if BDT_out < BDT_T1 or BDT_out >= BDT_T0:
                if debug: print("BDT cut NOT passed")
                continue

        nTightSelection+=1
    
    if runningOnData == True:
        if isHAnalysis: #change limits 
            if (CRFlag == 'SR' and bosonMass > 110. and bosonMass < 120.) : nEventsLeftSB  += 1 #50
            if (CRFlag == 'SR' and bosonMass > 130. and bosonMass < 140.) : nEventsRightSB += 1 #200
        if isZAnalysis:
            if (CRFlag == 'SR' and bosonMass > 75. and bosonMass < 85.) : nEventsLeftSB  += 1 # 50 80
            if (CRFlag == 'SR' and bosonMass > 96. and bosonMass < 105.) : nEventsRightSB += 1 #101 200

    #FILL HISTOS #####################################################################################################
    #if DATA -> Blind Analysis on boson inv mass plot  

    if runningOnData == True:
        if isDataBlind:
            if isZAnalysis:
                #if bosonMass < 80. or bosonMass > 100: histo_map["h_bosonMass"].Fill(bosonMass, eventWeight)
                blind_low_bin  = histo_map["h_bosonMass"].FindBin(85.)
                blind_high_bin = histo_map["h_bosonMass"].FindBin(96.)
                bin = histo_map["h_bosonMass"].FindBin(bosonMass)
                if bin < blind_low_bin or bin > blind_high_bin: histo_map["h_bosonMass"].Fill(bosonMass, eventWeight)
            if isHAnalysis:
                if isDAnalysis:
                    #if bosonMass < 120. or bosonMass > 130: histo_map["h_bosonMass"].Fill(bosonMass, eventWeight)
                    blind_low_bin  = histo_map["h_bosonMass"].FindBin(114.)
                    blind_high_bin = histo_map["h_bosonMass"].FindBin(126.)
                    bin = histo_map["h_bosonMass"].FindBin(bosonMass)
                else:
                    blind_low_bin  = histo_map["h_bosonMass"].FindBin(120.)
                    blind_high_bin = histo_map["h_bosonMass"].FindBin(130.)
                    bin = histo_map["h_bosonMass"].FindBin(bosonMass)
                if bin < blind_low_bin or bin > blind_high_bin: histo_map["h_bosonMass"].Fill(bosonMass, eventWeight)
        else:
            histo_map["h_bosonMass"].Fill(bosonMass, eventWeight)
    else:
        histo_map["h_bosonMass"].Fill(bosonMass, eventWeight)

    histo_map["h_mesonMass"].Fill(mesonMass, eventWeight) 
    histo_map["h_firstTrkPt"].Fill(firstTrkPt, eventWeight)
    histo_map["h_secondTrkPt"].Fill(secondTrkPt, eventWeight)
    histo_map["h_firstTrkEta"].Fill(firstTrkEta, eventWeight)    
    histo_map["h_secondTrkEta"].Fill(secondTrkEta, eventWeight)   
    histo_map["h_firstTrkPhi"].Fill(firstTrkPhi, eventWeight)    
    histo_map["h_secondTrkPhi"].Fill(secondTrkPhi, eventWeight)  
    histo_map["h_mesonPt"].Fill(mesonPt, eventWeight)
    histo_map["h_mesonEta"].Fill(mesonEta, eventWeight)
    histo_map["h_mesonIsoCh"].Fill(mesonIsoCh, eventWeight)
    histo_map["h_mesonIsoNeu"].Fill(mesonIsoNeu, eventWeight)
    histo_map["h_photonEnergy"].Fill(photonEt, eventWeight)
    histo_map["h_photonEta"].Fill(photonEta, eventWeight)
    histo_map["h_trksDeltaR"].Fill(trksDeltaR, eventWeight)#/mesonMass
    histo_map["h_nMuons"].Fill(nMuons, eventWeight)
    histo_map["h_nElectrons"].Fill(nElectrons, eventWeight)
    histo_map["h_lxy"].Fill(lxy, eventWeight)
    histo_map["h_slxy"].Fill(slxy, eventWeight)
    histo_map["h_sipPV"].Fill(sipPV, eventWeight)
    histo_map["h_sipBS"].Fill(sipBS, eventWeight)
    histo_map["h_mesonGammaDeltaPhi"].Fill(mesonGammaDeltaPhi, eventWeight)
    histo_map["h_cosTheta"].Fill(cosTheta, eventWeight)
    if isDAnalysis and -1. <= cosAlphaXY <= 1.:
        histo_map["h_cosAlphaXY"].Fill(cosAlphaXY, eventWeight)
        if cosAlphaXY >= 0.99:
            histo_map["h_cosAlphaXY_pos"].Fill(cosAlphaXY, eventWeight)
        if cosAlphaXY < -0.99:
            histo_map["h_cosAlphaXY_neg"].Fill(cosAlphaXY, eventWeight)

    
    #FILL TREE ########################################################################################################
    _bosonMass[0]    = bosonMass
    _mesonMass[0]    = mesonMass
    _firstTrkPt[0]   = firstTrkPt
    _secondTrkPt[0]  = secondTrkPt
    _firstTrkEta[0]  = firstTrkEta
    _secondTrkEta[0] = secondTrkEta
    _mesonPt[0]      = mesonPt
    _mesonEta[0]     = mesonEta
    _mesonIsoCh[0]   = mesonIsoCh
    _mesonIsoNeu[0]  = mesonIsoNeu
    _photonEt[0]     = photonEt
    _photonEta[0]    = photonEta 
    _trksDeltaR[0]   = trksDeltaR
    _eventWeight[0]  = eventWeight
    _lxy[0]          = lxy
    _slxy[0]         = slxy
    _sipPV[0]        = sipPV
    _sipBS[0]        = sipBS
    _mesonGammaDeltaPhi[0] = mesonGammaDeltaPhi
    _cosTheta[0]     = cosTheta
    _cosAlphaXY[0]   = cosAlphaXY

    tree_output.Fill()

    if debug:
        print("***********************************")
        print("*** EVENT RECORDED: tree filled ***")
        print("***********************************")
    
    #counters
    nEventsOverCuts += 1

#HISTO LABELS #########################################################################################################
histo_map["h_bosonMass"].GetXaxis().SetTitle("m_{meson#gamma} [GeV/c^2]")
histo_map["h_bosonMass"].SetTitle("Meson+Photon invariant mass")

histo_map["h_mesonMass"].GetXaxis().SetTitle("m_{meson} [GeV/c^2]")
histo_map["h_mesonMass"].SetTitle("Meson kin mass")

histo_map["h_firstTrkPt"].GetXaxis().SetTitle("pT_{trk} [GeV/c]")
histo_map["h_firstTrkPt"].SetTitle("Transverse momentum of the first charged particle (pT_{trk1})")

histo_map["h_secondTrkPt"].GetXaxis().SetTitle("pT_{trk} [GeV/c]")
histo_map["h_secondTrkPt"].SetTitle("Transverse momentum of the second charged particle (pT_{trk2})")

histo_map["h_firstTrkEta"].GetXaxis().SetTitle("#eta")
histo_map["h_firstTrkEta"].SetTitle("Pseudorapidity of the first charged particle (#eta_{trk1} )")

histo_map["h_secondTrkEta"].GetXaxis().SetTitle("#eta")
histo_map["h_secondTrkEta"].SetTitle("Pseudorapidity of the second charged particle (#eta_{trk2})")

histo_map["h_firstTrkPhi"].GetXaxis().SetTitle("#phi [rad]")
histo_map["h_firstTrkPhi"].SetTitle("Azimuthal angle of the first charged particle (#phi_{trk1})")

histo_map["h_secondTrkPhi"].GetXaxis().SetTitle("#phi [rad]")
histo_map["h_secondTrkPhi"].SetTitle("Azimuthal angle of the second charged particle (#phi_{trk2})")

histo_map["h_mesonPt"].GetXaxis().SetTitle("pT_{meson} [GeV]") 
histo_map["h_mesonPt"].SetTitle("Transverse kin momentum of the meson")

histo_map["h_mesonEta"].GetXaxis().SetTitle("#eta")
histo_map["h_mesonEta"].SetTitle("Kin pseudorapidity of the meson")

histo_map["h_mesonIsoCh"].GetXaxis().SetTitle("sum pT_{trks}/pT_{meson}")
histo_map["h_mesonIsoCh"].SetTitle("Charged isolation of the meson")

histo_map["h_mesonIsoNeu"].GetXaxis().SetTitle("sum pT_{neu}/pT_{meson}")
histo_map["h_mesonIsoNeu"].SetTitle("Neutral isolation of the meson")

histo_map["h_trksDeltaR"].GetXaxis().SetTitle("#DeltaR_{trk^{+}trk^{-} }")
histo_map["h_trksDeltaR"].SetTitle("Delta R of the couple")

histo_map["h_photonEnergy"].GetXaxis().SetTitle("E_{T}^{#gamma}[GeV]")
histo_map["h_photonEnergy"].SetTitle("Energy of the photon")

histo_map["h_photonEta"].GetXaxis().SetTitle("#eta_{#gamma}")
histo_map["h_photonEta"].SetTitle("Eta of the photon")

histo_map["h_nMuons"].GetXaxis().SetTitle("nMuons over selection")
histo_map["h_nMuons"].SetTitle("# of muons")

histo_map["h_nElectrons"].GetXaxis().SetTitle("nElectrons over selection")
histo_map["h_nElectrons"].SetTitle("# of electrons") 

histo_map["h_lxy"].GetXaxis().SetTitle("L_{xy} [mm]")
histo_map["h_lxy"].SetTitle("Transverse decay length")

histo_map["h_slxy"].GetXaxis().SetTitle("L_{xy}/#sigma(L_{xy})")
histo_map["h_slxy"].SetTitle("Transverse decay length significance")

histo_map["h_sipPV"].GetXaxis().SetTitle("IP/#sigma(IP) (PV)")
histo_map["h_sipPV"].SetTitle("Impact parameter significance (PV)") 

histo_map["h_sipBS"].GetXaxis().SetTitle("IP/#sigma(IP) (BS)")
histo_map["h_sipBS"].SetTitle("Impact parameter significance (BS)")

histo_map["h_mesonGammaDeltaPhi"].GetXaxis().SetTitle("")
histo_map["h_mesonGammaDeltaPhi"].SetTitle("#Delta_#phi between meson and photon")

histo_map["h_cosTheta"].GetXaxis().SetTitle("")
histo_map["h_cosTheta"].SetTitle("Cosine of the angle between meson and a trk")

if isDAnalysis:
    histo_map["h_cosAlphaXY"].GetXaxis().SetTitle("cos(#alpha_{XY})")
    histo_map["h_cosAlphaXY"].SetTitle("Transverse pointing angle cosine (BS)")

    histo_map["h_cosAlphaXY_pos"].GetXaxis().SetTitle("cos(#alpha_{XY})")
    histo_map["h_cosAlphaXY_pos"].SetTitle("Transverse pointing angle cosine (BS)")

    histo_map["h_cosAlphaXY_neg"].GetXaxis().SetTitle("cos(#alpha_{XY})")
    histo_map["h_cosAlphaXY_neg"].SetTitle("Transverse pointing angle cosine (BS)")

histo_map["h_efficiency"].GetXaxis().SetTitle("")
histo_map["h_efficiency"].GetYaxis().SetTitle("#epsilon (%)")

#Tree writing ##########################################################################################################
#tree_output.Write()


#Variables for cut overflow
if not isHrareInput:
    h_Events = histo_map["h_efficiency"]
    bin1content  = h_Events.GetBinContent(1)
    bin2content  = h_Events.GetBinContent(2)
    bin3content  = h_Events.GetBinContent(3)
    bin4content  = h_Events.GetBinContent(4)
    bin5content  = h_Events.GetBinContent(5)
    if isBDT: bin6content = nTightSelection

    #variables for final print
    nEventsProcessed = bin1content
    nEventsTriggered = bin2content
    nEventsPhoton = bin3content
    nEventsMesonMassSR = nEventsRightSB + nEventsLeftSB

    nSignal      = bin1content
    scale_factor = 100/nSignal

    histo_map["h_efficiency"].Fill(0.5,bin1content*scale_factor)
    histo_map["h_efficiency"].Fill(1.5,bin2content*scale_factor)
    histo_map["h_efficiency"].Fill(2.5,bin3content*scale_factor)
    histo_map["h_efficiency"].Fill(3.5,bin4content*scale_factor)
    histo_map["h_efficiency"].Fill(4.5,bin5content*scale_factor)
    if isBDT: histo_map["h_efficiency"].Fill(5.5,bin6content*scale_factor)    


    histo_map["h_efficiency"].GetXaxis().SetBinLabel(1,"Events processed")
    histo_map["h_efficiency"].GetXaxis().SetBinLabel(2,"Events triggered")
    histo_map["h_efficiency"].GetXaxis().SetBinLabel(3,"Photon requested")
    histo_map["h_efficiency"].GetXaxis().SetBinLabel(4,"Best couple found")
    histo_map["h_efficiency"].GetXaxis().SetBinLabel(5,"trk-cand pT selection")
    if isBDT:  histo_map["h_efficiency"].GetXaxis().SetBinLabel(6,"Tight selection")

    c11 = ROOT.TCanvas()
    c11.cd()
    histo_map["h_efficiency"].SetFillColor(1) 
    histo_map["h_efficiency"].SetFillStyle(3003)
    ROOT.gStyle.SetPaintTextFormat("4.2f %")
    ROOT.gStyle.SetOptStat(0)
    histo_map["h_efficiency"].SetMarkerSize(1.4)
    if isBDT: histo_map["h_efficiency"].GetXaxis().SetRangeUser(0.,5.1)
    else: histo_map["h_efficiency"].GetXaxis().SetRangeUser(0.,4.1)
    #histo_map["h_efficiency"].GetYaxis().SetRangeUser(0.,30.)
    #histo_map["h_efficiency"].SetMaximum(max(histo_map["h_efficiency"].GetHistogram().GetMaximum(),30.))
    histo_map["h_efficiency"].Draw("HIST TEXT0")

    if not runningOnData:
        h_effinciencyName = os.path.basename(output_filename).replace(".root","") 
        if isHAnalysis:
            c11.SaveAs("/eos/user/e/eferrand/Work/CMSSW_15_0_6/src/HZMesonGammaAnalysis/HZMesonGamma/test/histos/H/"+h_effinciencyName+"_hefficiency.pdf")       
            c11.SaveAs("/eos/user/e/eferrand/Work/CMSSW_15_0_6/src/HZMesonGammaAnalysis/HZMesonGamma/test/histos/H/"+h_effinciencyName+"_hefficiency.png")
        if isZAnalysis:
            c11.SaveAs("/eos/user/e/eferrand/Work/CMSSW_15_0_6/src/HZMesonGammaAnalysis/HZMesonGamma/test/histos/Z/"+h_effinciencyName+"_hefficiency.pdf")       
            c11.SaveAs("/eos/user/e/eferrand/Work/CMSSW_15_0_6/src/HZMesonGammaAnalysis/HZMesonGamma/test/histos/Z/"+h_effinciencyName+"_hefficiency.png")

#FINAL PRINTS ###########################################################
print("\n\nCUT OVERFLOW")
print("---------------------------------------")
print("CRflag                    = ",CRFlag)
if not isHrareInput:
    print("nEventsProcessed          = ", nEventsProcessed)
    print("nEventsTriggered          = ", nEventsTriggered)
    print("nEventsPhoton             = ", nEventsPhoton)
else:
    print("Events from Hrare         = ", nentries)
if not isSignalPlusControlRegion:
    print("nEventsAfterRegionDefiner = ",nEventsAfterRegionDefiner," (split in SR or CR of the meson inv mass)")
print("nEventsOverLeptonVeto     = ",nEventsOverLeptonVeto," (n. events without any electron or muon)")
print("nEventsInBosonMassRange   = ",nEventsInBosonMassRange," (n. events in 50 < bosonMass < 200 GeV)")
if not isHrareInput:
    print("nEventsMesonMassSR = ", nEventsMesonMassSR)
print("\n----------- SUMMARY -----------------------")
#if isBDT:
    #print("BDT output used = ",BDT_OUT)
if not runningOnData:
    print("Signal MC sample")
if isBDT:
    print("n. events after preselection = ",jentry)
print("nEventsInBosonMassRange   = ",nEventsInBosonMassRange," (n. events in 50 < bosonMass < 200 GeV)")
print("n. events after cuts      = " , nEventsOverCuts)

if runningOnData and CRFlag == 'SR':
    print( "n. events in the left sideband counted = ",nEventsLeftSB)
    print("n. events in the right sideband counted = ",nEventsRightSB) 
    print( "Total events in the sidebands = ", nEventsRightSB + nEventsLeftSB)

if not runningOnData and not isHrareInput:
    #print("Signal weight sum   = ",float(weightSum))
    #if isPhiAnalysis: print "Signal integral     = ",histo_map["h_ZMass"].Integral()
    #else : print "Signal integral     = ",histo_map["h_ZMass"].Integral()#/(weightSum_eff)*(1928000/0.0336)*luminosity
    #print "Total signal weight = ",weightSum_eff
    print("Total signal events       = ",bin1content)
    print("Signal efficiency         = ",nEventsOverCuts/bin1content)
    #print "new eff             = ",weightSum/weightSum_eff

if isHrareInput:
    print("Hrare input events        = ", nentries)
    print("Events after cuts         = ", nEventsOverCuts)
    if nentries > 0:
        print("Downstream efficiency     = ", nEventsOverCuts/nentries)
    print("Boson mass integral       = ", histo_map["h_bosonMass"].Integral())
    
print("-------------------------------------------\n\n")

#HISTOS WRITING ########################################################################################################
fOut.cd()
for hist_name in list_histos:
    histo_map[hist_name].Write()

fOut.Write()
fOut.Close()