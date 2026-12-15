import ROOT
import math
import copy
import array
import argparse
import os
import tdrstyle, CMS_lumi
import cmsstyle
from ROOT import gROOT

import matplotlib.pyplot as plt  # matplotlib library
import mplhep as hep  # HEP (CMS) extensions/styling on top of mpl

# For constructing examples
import hist  # histogramming library
import numpy as np

#Supress the opening of many Canvas's
ROOT.gROOT.SetBatch(True)   

#by giulio: using mathplot lib
cmsstyle.setCMSStyle()
cmsstyle.SetEnergy(13.6)
cmsstyle.SetLumi(34.8, run=None)
cmsstyle.SetExtraText('')


isTightSelection = False
isPhiAnalysis    = False # for H/Z -> Phi Gamma
isRhoAnalysis    = False # for H/Z -> Rho Gamma
isKAnalysis      = False # for H -> K*0 Gamma
isDAnalysis      = False # for H -> D0* Gamma

isHAnalysis   = False
isZAnalysis   = False


parser = argparse.ArgumentParser(description="Overlay Data vs CR-background vs Signal for HZ→Meson+γ analysis")
parser.add_argument("signal_scale", help="Scale factor for signal histogram")
parser.add_argument("tightSelection", help="Use tight selection, type tight or loose")
parser.add_argument("boson_channel", help="Define boson, type H or Z")
parser.add_argument("meson_channel", help="Define channel, type phi or rho or K or D")
parser.add_argument("datafile",  help="ROOT file with DATA histograms")
parser.add_argument("signalfile", help="ROOT file with SIGNAL histograms")
parser.add_argument("sidebandsfile", help="ROOT file with SIDEBANDS histograms")

args = parser.parse_args()

scale_str = f"{float(args.signal_scale):.0e}" #signal amplification in scientific notation
CR_magnify = 1.

#plotOnlyData = False

if args.tightSelection == "tight": isTightSelection = True
    #inputnames = ["Data","Signal"]

elif args.tightSelection == "loose": isTightSelection = False
    #inputnames = ["Data","Signal","SidebandsNorm"]

if args.boson_channel == "H": 
    isHAnalysis = True
    print("Boson: Higgs")  
elif args.boson_channel == "Z":
    isZAnalysis = True
    print("Boson: Z")

if args.meson_channel == "phi":
    isPhiAnalysis = True
    print("Meson: phi") 
elif args.meson_channel == "rho": 
    isRhoAnalysis = True
    print("Meson: rho") 
elif args.meson_channel == "K": 
    isKAnalysis = True
    print("Meson: K*0")
elif args.meson_channel == "D": 
    isDAnalysis = True
    print("Meson: D*0")

if isHAnalysis and isPhiAnalysis: signal_magnify = float(args.signal_scale)*1.68*0.00001
if isHAnalysis and isRhoAnalysis: signal_magnify = float(args.signal_scale)*2.31*0.000001
if isHAnalysis and isKAnalysis: signal_magnify   = float(args.signal_scale)*0.0000000000000000001
if isHAnalysis and isDAnalysis: signal_magnify   = float(args.signal_scale)*0.000000000000000000000000001
if isZAnalysis and isPhiAnalysis: signal_magnify = float(args.signal_scale)*4.19*0.00000001
if isZAnalysis and isRhoAnalysis: signal_magnify = float(args.signal_scale)*1.04*0.00000001



list_inputfiles = [args.datafile, args.signalfile, args.sidebandsfile]
fileIn = ROOT.TFile(list_inputfiles[0])

inputnames = ["Data","Signal","SidebandsNorm"]

#CMS-style plotting 
tdrstyle.setTDRStyle()
iPeriod = 4
iPos = 10
CMS_lumi.lumiTextSize = 0.9
CMS_lumi.cmsTextSize = 1.
CMS_lumi.lumi_13TeV = "108.95 fb^{-1}"
CMS_lumi.relPosX = 0.045                                                                                                                                                                                                                                            
CMS_lumi.relPosY = 0.035 
CMS_lumi.relExtraDY = 1.1

hstack     = dict()
hsignal    = dict()
#hsignalggH = dict()
#hsignalVBF = dict()
hdata      = dict()
canvas     = dict()
histo_container = [] #just for memory management

#Get the list of histograms
signalfile = ROOT.TFile.Open(args.signalfile)

list_histos = []
keylist = signalfile.GetListOfKeys()
key = ROOT.TKey()
for key in keylist :
    obj_class = ROOT.gROOT.GetClass(key.GetClassName())
    if not obj_class.InheritsFrom("TH1"): continue
    if not (key.ReadObj().GetName() == "h_efficiency" or key.ReadObj().GetName() == "h_cutOverflow"): list_histos.append(key.ReadObj().GetName()) #h_efficiency and h_cutOverflow is a plot plotted in other way   
        

for hname in list_histos: hstack[hname] = ROOT.THStack("hstack_" + hname,"")

#COLOR MASK
colors_mask = dict()
#colors_mask["bkgEstimationCR"]   = ROOT.kRed-7
#colors_mask["Sidebands"]         = ROOT.kRed-7
if isPhiAnalysis:
    colors_mask["SidebandsNorm"] = ROOT.kCyan-7
    decayChannel = "#phi#gamma "
elif isRhoAnalysis:
    colors_mask["SidebandsNorm"] = ROOT.kRed-4
    decayChannel = "#rho#gamma "
elif isKAnalysis:
    colors_mask["SidebandsNorm"] = ROOT.kGreen-7
    decayChannel = "K*#gamma "
elif isDAnalysis:
    colors_mask["SidebandsNorm"] = ROOT.kViolet-4
    decayChannel = "D*#gamma "


colors_mask["GammaJets"]           = ROOT.kOrange
colors_mask["QCD"]                 = ROOT.kRed
colors_mask["ttbarToSemiLeptonic"] = ROOT.kRed-4
colors_mask["ttbarlnu"]            = ROOT.kRed+2
colors_mask["ttbarToHadronic"]     = ROOT.kRed-4


leg1 = ROOT.TLegend(0.65,0.75,0.95,0.95) #right positioning
#leg1 = ROOT.TLegend(0.321,0.58,0.981,0.95) #right positioning
leg1.SetHeader(" ")
leg1.SetFillColorAlpha(0,0.)
leg1.SetBorderSize(0)
leg1.SetLineColor(1)
leg1.SetLineStyle(1)
leg1.SetLineWidth(1)
leg1.SetFillStyle(1001)
leg1.SetNColumns(1)

#create a list of histos you don't want to plot with bkg estimation
#histo_blacklist = {"h_genPhotonEt","h_genMesonPt","h_RecoVsGenPhotonPtRel","h_RecoVsGenMesonPtRel","h_MrecoMinusMgen"} 

rebin_map = {}

#LOOP OVER DATA, SIGNAL AND SIDEBANDS FILES
for filename in list_inputfiles: # data, signal, sidebands
    fileIn = ROOT.TFile(filename)
    sample_name = os.path.basename(filename).split("_")[-1].replace(".root","") 
    print("=============== ", sample_name)
    for histo_name in list_histos:
        #if histo_name in histo_blacklist: continue
        histo = fileIn.Get(histo_name)
        print("histo_name = ", histo_name)
        # Set to 0 the bins containing negative values, due to negative weights
        hsize = histo.GetSize() - 2 # GetSize() returns the number of bins +2 (that is + overflow + underflow) 
        for bin in range(1, hsize+1): # The +1 is in order to get the last bin
            bincontent = histo.GetBinContent(bin)
            if bincontent < 0.: histo.SetBinContent(bin, 0.)

        histo_container.append(copy.copy(histo))
        
        '''
        if not histo_name == "h_nMuons" and not histo_name == "h_nElectrons":
            if isTightSelection and not (histo_name == "h_mesonIso" or histo_name == "h_bosonMass"): histo_container[-1].Rebin(6)
            elif isTightSelection and histo_name == "h_bosonMass" and isPhiAnalysis: histo_container[-1].Rebin(6)
            elif isTightSelection and histo_name == "h_bosonMass" and isRhoAnalysis: histo_container[-1].Rebin(5)
            elif not isTightSelection and isHAnalysis and histo_name == "h_bosonMass":  histo_container[-1].Rebin(4)                            
            else: histo_container[-1].Rebin(4)
        '''
        '''
        if histo_name not in rebin_map:
            if histo_name in ["h_nMuons", "h_nElectrons", "h_lxy", "h_slxy", "h_sipPV", "h_sipBS"]: rebin_map[histo_name] = 1  # no rebin
            else:
                entries = histo.GetEntries()

                # Default
                rebin_factor = 4
                # MVA → small statistic
                if entries < 200: rebin_factor = 10
                elif entries < 1000: rebin_factor = 6
                else: rebin_factor = 4

                # exceptions
                if histo_name == "h_bosonMass":
                    if isPhiAnalysis: rebin_factor = max(rebin_factor, 6)
                    elif isRhoAnalysis: rebin_factor = max(rebin_factor, 5)
                #if histo_name == "h_mesonMass": rebin_factor = max(rebin_factor, 2)  # not too strong
                #if histo_name == "h_mesonIso": rebin_factor = max(rebin_factor, 4)

                #save
                rebin_map[histo_name] = rebin_factor
        '''

        #apply the same rebinning to all the 3 sets of histograms
        #histo_container[-1].Rebin(rebin_map[histo_name])

        if sample_name == "Signal":
            histo_container[-1].SetLineStyle(1)   
            histo_container[-1].SetLineColor(4)   #4 for blue, 2 for red
            histo_container[-1].SetLineWidth(4)   #kind of thick
            hsignal[histo_name] = histo_container[-1]
            
              
        elif "Data" in sample_name :
            histo_container[-1].SetMarkerStyle(20)   #point
            histo_container[-1].SetBinErrorOption(ROOT.TH1.kPoisson)
            if isHAnalysis and histo_name == "h_bosonMass":
                if isDAnalysis:
                    blind_low_bin  = histo_container[-1].FindBin(114.)
                    blind_high_bin = histo_container[-1].FindBin(126.)
                else: 
                    blind_low_bin  = histo_container[-1].FindBin(120.)
                    blind_high_bin = histo_container[-1].FindBin(130.)
                for b in range(blind_low_bin, blind_high_bin + 1):
                    histo_container[-1].SetBinContent(b, 0.)
                    histo_container[-1].SetBinError(b, 0.)
            if isZAnalysis and histo_name == "h_bosonMass":
                blind_low_bin  = histo_container[-1].FindBin(85.)
                blind_high_bin = histo_container[-1].FindBin(96.)
                for b in range(blind_low_bin, blind_high_bin + 1):
                    histo_container[-1].SetBinContent(b, 0.)
                    histo_container[-1].SetBinError(b, 0.)
            '''
            if not isTightSelection and isHAnalysis and isKAnalysis and histo_name == "h_mesonMass":
                low_bin = histo_container[-1].FindBin(0.8)
                high_bin = histo_container[-1].FindBin(0.99)
                blind_low_bin  = histo_container[-1].FindBin(0.842)
                blind_high_bin = histo_container[-1].FindBin(0.942)
                for b in range(low_bin, blind_low_bin):
                    histo_container[-1].SetBinContent(b, 0.)
                    histo_container[-1].SetBinError(b, 0.)
                for b in range(blind_high_bin +1, high_bin):
                    histo_container[-1].SetBinContent(b, 0.)
                    histo_container[-1].SetBinError(b, 0.)
            '''
            hdata[histo_name] = histo_container[-1]

        else:
            histo_container[-1].SetFillColor(colors_mask[sample_name])
            histo_container[-1].SetLineColor(colors_mask[sample_name])
            histo_container[-1].SetBinErrorOption(ROOT.TH1.kPoisson)
            if isPhiAnalysis and histo_name == "h_mesonMass":
                blind_low_bin  = histo_container[-1].FindBin(1.008)
                blind_high_bin = histo_container[-1].FindBin(1.032)
                for b in range(blind_low_bin, blind_high_bin + 1):
                    histo_container[-1].SetBinContent(b, 0.)
                    histo_container[-1].SetBinError(b, 0.)

            if isRhoAnalysis and histo_name == "h_mesonMass":
                blind_low_bin  = histo_container[-1].FindBin(0.62)
                blind_high_bin = histo_container[-1].FindBin(0.92)
                for b in range(blind_low_bin, blind_high_bin + 1):
                    histo_container[-1].SetBinContent(b, 0.)
                    histo_container[-1].SetBinError(b, 0.)
 
                
            if isHAnalysis and isKAnalysis and histo_name == "h_mesonMass":
                blind_low_bin  = histo_container[-1].FindBin(0.842)
                blind_high_bin = histo_container[-1].FindBin(0.942)
                for b in range(blind_low_bin, blind_high_bin + 1):
                    histo_container[-1].SetBinContent(b, 0.)
                    histo_container[-1].SetBinError(b, 0.)
            hstack[histo_name].Add(histo_container[-1])

        #if plotOnlyData: hstack[histo_name].Add(histo_container[-1])


        if histo_name == "h_bosonMass" : #Add the legend only once (InvMass_TwoTrk_Photon is just a random variable)            
            if not sample_name == "Data" and not sample_name == "Signal": leg1.AddEntry(histo_container[-1],"bkg estimation","f")                
            elif sample_name == "Data": leg1.AddEntry(histo_container[-1],sample_name,"ep")            
            elif sample_name == "Signal": leg1.AddEntry(histo_container[-1],decayChannel + f"BR = BR_{{theo}}#times {scale_str}", "l")
            #leg1.AddEntry(histo_container[-1],"signal_magnify","f")##################################
   
    fileIn.Close()


for histo_name in list_histos:
    #if histo_name in histo_blacklist: continue
    canvas[histo_name] = ROOT.TCanvas("Canvas_" + histo_name,"",200,106,600,600)
    canvas[histo_name].cd()
 
    #if not plotOnlyData :   ##########################################
    pad1 = ROOT.TPad("pad_" + histo_name,"",0,0.28,1,1.)
    pad2 = ROOT.TPad("pad_" + histo_name,'',0,0.01,1,0.27)
    #pad1.SetTopMargin(0.047)
    pad1.SetBottomMargin(0.02)
    pad1.SetBorderMode(0)
    pad1.SetBorderSize(0)
    pad1.SetFrameBorderSize(0)
    pad1.SetTicks(2,1) #ticks on the right and the upper axis are drawn inside
    pad2.SetBorderSize(0)
    pad2.SetFrameBorderSize(0)
    pad2.SetBottomMargin(0.3)
    pad2.SetBorderMode(0)
    pad1.Draw()
    pad2.Draw()
    if histo_name in ["h_nMuons", "h_nElectrons", "h_cosAlphaXY", "h_cosAlphaXY_pos", "h_cosAlphaXY_neg"]:
        pad1.SetLogy()     
    pad1.cd()

    hstack[histo_name].SetTitle("")
    hdata[histo_name].SetTitle("")
    hsignal[histo_name].SetTitle("")
    #hsignalggH[histo_name].SetTitle("")
    #hsignalVBF[histo_name].SetTitle("")


    #if not plotOnlyData :
    hstack[histo_name].Draw("histo")
    hstack[histo_name].GetYaxis().SetTitleSize(0.07)
    hstack[histo_name].GetYaxis().SetTitleOffset(0.7)
    hstack[histo_name].GetYaxis().SetTitle("Events")
    hstack[histo_name].SetTitle("#sqrt{s} = 13.6 TeV       lumi =  108.95/fb")
    hstack[histo_name].GetXaxis().SetLabelOffset(999)
    hstack[histo_name].GetYaxis().SetMaxDigits(3)

    if histo_name in ["h_nMuons", "h_nElectrons", "h_cosAlphaXY", "h_cosAlphaXY_pos", "h_cosAlphaXY_neg"]:        
        hstack[histo_name].SetMaximum(10 * hdata[histo_name].GetMaximum())
        hstack[histo_name].SetMinimum(1.)  #cannot use values < 1 otherwise log is negative
    #elif histo_name == "h_bosonMass" and isTightSelection: hstack[histo_name].SetMaximum(2.* hdata[histo_name].GetMaximum()) 
    #elif histo_name == "h_bosonMass" and isTightSelection and not isPhi : hstack[histo_name].SetMaximum(2.* hdata[histo_name].GetMaximum())      
    elif histo_name == "h_mesonMass" : 
        max_data = hdata[histo_name].GetMaximum()
        max_bkg  = hstack[histo_name].GetMaximum()
        max_all  = max(max_data, max_bkg)
        hstack[histo_name].SetMaximum(1.5 * max_all)               
    else:
        hstack[histo_name].SetMaximum(1.5 * hdata[histo_name].GetMaximum())


    if histo_name == "h_bosonMass":
        hstack[histo_name].GetXaxis().SetTitle("m_{ditrk#gamma} [GeV]")
        if isHAnalysis: hstack[histo_name].GetXaxis().SetRangeUser(110., 140.)
        if isZAnalysis: hstack[histo_name].GetXaxis().SetRangeUser(60., 200.)
        
    if histo_name == "h_mesonMass" :
        hstack[histo_name].GetXaxis().SetTitle("m_{ditrk} [GeV]")
        if isPhiAnalysis: hstack[histo_name].GetXaxis().SetRangeUser(1.00, 1.04)
        elif isRhoAnalysis: hstack[histo_name].GetXaxis().SetRangeUser(0.5, 1.)
        elif isKAnalysis: hstack[histo_name].GetXaxis().SetRangeUser(0.8, 0.99)

    if histo_name == "h_firstTrkPt" :
        hstack[histo_name].GetXaxis().SetTitle("p_{T}^{Trk_{1}} [GeV]")
        #hstack[histo_name].GetXaxis().SetRangeUser(15.,60.)

    if histo_name == "h_secondTrkPt" :
        hstack[histo_name].GetXaxis().SetTitle("p_{T}^{Trk_{2}} [GeV]")
        #hstack[histo_name].GetXaxis().SetRangeUser(5.,50.)

    if histo_name == "h_firstTrkEta" :
        hstack[histo_name].GetXaxis().SetTitle("#eta_{Trk_{1}}")
        hstack[histo_name].GetXaxis().SetRangeUser(-2.5,2.5)

    if histo_name == "h_secondTrkEta" :
        hstack[histo_name].GetXaxis().SetTitle("#eta_{Trk_{2}}")
        hstack[histo_name].GetXaxis().SetRangeUser(-2.5,2.5)

    if histo_name == "h_mesonPt" :
        hstack[histo_name].GetXaxis().SetTitle("p_{T}^{ditrk} [GeV]")

    if histo_name == "h_mesonEta" :
        hstack[histo_name].GetXaxis().SetTitle("#eta_{ditrk}")
        hstack[histo_name].GetXaxis().SetRangeUser(-2.5,2.5)

    if histo_name == "h_firstTrkPhi" :
        hstack[histo_name].GetXaxis().SetTitle("#phi_{Trk_{1}} [rad]")

    if histo_name == "h_secondTrkPhi" :
        hstack[histo_name].GetXaxis().SetTitle("#phi_{Trk_{2}} [rad]")
    '''
    if histo_name == "h_firstTrkIso" :
        hstack[histo_name].GetXaxis().SetTitle("p_{T}^{Trk_{1}}/(#Sigmap_{T} + p_{T}^{Trk_{1}})")
        #if isTightSelection: hstack[histo_name].GetXaxis().SetRangeUser(0.6,1.)

    if histo_name == "h_secondTrkIso" :
        hstack[histo_name].GetXaxis().SetTitle("p_{T}^{Trk_{2}}/(#Sigmap_{T} + p_{T}^{Trk_{2}})")
        #if isTightSelection: hstack[histo_name].GetXaxis().SetRangeUser(0.5,1.)

    if histo_name == "h_firstTrkIsoCh" :
        hstack[histo_name].GetXaxis().SetTitle("p_{T}^{Trk_{1}}/(#Sigmap_{T}^{ch} + p_{T}^{Trk_{1}})")      
        #if isTightSelection: hstack[histo_name].GetXaxis().SetRangeUser(0.94,1.)

    if histo_name == "h_secondTrkIsoCh" :
        hstack[histo_name].GetXaxis().SetTitle("p_{T}^{Trk_{2}}/(#Sigmap_{T}^{ch} + p_{T}^{Trk_{2}})")
        #if isTightSelection: hstack[histo_name].GetXaxis().SetRangeUser(0.92,1.)
    '''
    if histo_name == "h_mesonIsoCh" :
        hstack[histo_name].GetXaxis().SetTitle("p_{T}^{ditrk}/(#Sigmap_{T} + p_{T}^{ditrk})")
        #if isTightSelection: hstack[histo_name].GetXaxis().SetRangeUser(0.7,1.)


    if histo_name == "h_mesonIsoNeu" :
        hstack[histo_name].GetXaxis().SetTitle("p_{T}^{ditrk}/(#Sigmap_{T}^{0} + p_{T}^{ditrk})")
        #if isTightSelection: hstack[histo_name].GetXaxis().SetRangeUser(0.7,1.)

    if histo_name == "h_trksDeltaR" :
        hstack[histo_name].GetXaxis().SetTitle("#DeltaR_{ditrk}")
    
    if histo_name == "h_photonEnergy" :
        hstack[histo_name].GetXaxis().SetTitle("E_{T}^{#gamma}[GeV]")
        #hstack[histo_name].GetXaxis().SetRangeUser(35.,160.)
        #if isTightSelection: hstack[histo_name].GetXaxis().SetRangeUser(35.,120.)

    if histo_name == "h_photonEta" :
        hstack[histo_name].GetXaxis().SetTitle("#eta_{#gamma}")

    if histo_name == "h_nElectrons" :
        hstack[histo_name].GetXaxis().SetTitle("n.electrons")
        hstack[histo_name].GetXaxis().SetRangeUser(-0.5,2.5)

    if histo_name == "h_nMuons" :
        hstack[histo_name].GetXaxis().SetTitle("n.muons")
        hstack[histo_name].GetXaxis().SetRangeUser(-0.5,3.5)
    
    if histo_name == "h_mesonGammaDeltaPhi" :
        hstack[histo_name].GetXaxis().SetTitle("#Delta#phi_{meson, #gamma} [rad] ")

    if histo_name == "h_lxy" :
        hstack[histo_name].GetXaxis().SetTitle("Transverse decay length [mm]")

    if histo_name == "h_slxy" :
        hstack[histo_name].GetXaxis().SetTitle("Transverse decay length significance")

    if histo_name == "h_sipPV" :
        hstack[histo_name].GetXaxis().SetTitle("Impact parameter significance (PV)")

    if histo_name == "h_sipBS" :
        hstack[histo_name].GetXaxis().SetTitle("Impact parameter significance (BS)")

    if histo_name == "h_cosTheta" :
        hstack[histo_name].GetXaxis().SetTitle("Cosine of the angle between meson and a trk")

    if histo_name in ["h_cosAlphaXY", "h_cosAlphaXY_pos", "h_cosAlphaXY_neg"]:
        hstack[histo_name].GetXaxis().SetTitle("cos(#alpha_{XY}) (BS)")
        hstack[histo_name].GetXaxis().SetNdivisions(505)
    
        
    

    
    

    hstack[histo_name].Draw("SAME,histo")

    '''
    if plotOnlyData:
        hstack[histo_name].Draw("")
        hstack[histo_name].GetYaxis().SetTitleSize(0.07)
        hstack[histo_name].GetYaxis().SetTitleOffset(0.7)
        hstack[histo_name].GetYaxis().SetTitle("Events")
        hstack[histo_name].SetTitle("#sqrt{s} = 13 TeV       lumi = 39.54/fb")
        #hstack[histo_name].GetXaxis().SetLabelOffset(999)
        hstack[histo_name].GetYaxis().SetMaxDigits(2)

        if histo_name == "h_mesonMass" :
            hstack[histo_name].SetMaximum(2.1 * hdata[histo_name].GetMaximum())
            if isPhiAnalysis:
                hstack[histo_name].GetXaxis().SetRangeUser(1.,1.04)
                hstack[histo_name].GetXaxis().SetTitle("m_{KK} [GeV]")
            elif isRhoAnalysis:
                hstack[histo_name].GetXaxis().SetRangeUser(0.55, 1.)
                hstack[histo_name].GetXaxis().SetTitle("m_{#pi#pi} [GeV]")
            elif isKAnalysis: 
                hstack[histo_name].GetXaxis().SetRangeUser(0.9, 0.99)
                hstack[histo_name].GetXaxis().SetTitle("m_{K#pi} [GeV]")
    
    '''
    if signal_magnify != 1:
        hsignal[histo_name].Scale(signal_magnify)   
        if histo_name == "h_bosonMass" and isPhiAnalysis: hsignal[histo_name].Scale(0.2) #0.2
        if histo_name == "h_bosonMass" and isRhoAnalysis: hsignal[histo_name].Scale(0.2)#0.2
        if histo_name == "h_bosonMass" and isKAnalysis: hsignal[histo_name].Scale(0.2)#0.2
        
        #hsignalggH[histo_name].Rebin(1/5)#do this to have more granularity in the signal curve

    hdata[histo_name].Draw("SAME,E1,X0")
    hsignal[histo_name].Draw("SAME,hist")
    #hsignalggH[histo_name].Draw("SAME,hist")
    #hsignalVBF[histo_name].Draw("SAME,hist")


    hMCErr = copy.deepcopy(hstack[histo_name].GetStack().Last())
    hMCErr_size = hMCErr.GetSize() - 2
    hMCErr.SetFillStyle(3005)
    hMCErr.SetMarkerStyle(0)
    hMCErr.SetFillColor(ROOT.kBlack)
    hMCErr.SetLineColor(0)
    #if not plotOnlyData : 
    hMCErr.Draw("sameE2")

    leg1.Draw()

    #if not plotOnlyData:
    CMS_lumi.CMS_lumi(pad1, iPeriod, iPos) #Print integrated lumi and energy information
    #else: CMS_lumi.CMS_lumi(canvas[histo_name], iPeriod, iPos) #Print integrated lumi and energy information


    ################################################

    #if not plotOnlyData :
    pad2.cd()
    pad2.SetTopMargin(0.03)
    pad2.SetFillColor(0)
    pad2.SetFillStyle(0)
    ROOT.gStyle.SetOptStat(0)
    totalMC = copy.deepcopy(hMCErr)
    totalData = copy.deepcopy(hdata[histo_name])
    totalData_forErrors = copy.deepcopy(hdata[histo_name])
    totalData.Divide(totalMC)

    for bin in range(1,hMCErr_size+1):
    
        #Set MC error band to MC relative uncertainty
        if not totalMC.GetBinContent(bin) == 0:
            new_MC_BinError = totalMC.GetBinError(bin)/totalMC.GetBinContent(bin)
        else: new_MC_BinError = 0.

        #Set data/MC ratio points error bar to data relative uncertainty
        if not totalData_forErrors.GetBinContent(bin) == 0:
            new_Data_BinError = totalData_forErrors.GetBinError(bin)/totalData_forErrors.GetBinContent(bin)
        else: new_Data_BinError = 0.

        totalMC.SetBinError(bin,new_MC_BinError)
        totalMC.SetBinContent(bin,1.)
        totalData.SetBinError(bin,new_Data_BinError)

    totalData.SetTitle("")
    totalData.SetMarkerStyle(8)
    totalData.SetMarkerColor(1)
    totalData.SetLineColor(1)
    totalData.GetYaxis().SetLabelSize(0.1)
    totalData.GetYaxis().SetTitle("Data/Bkg")
    totalData.GetYaxis().SetTitleSize(0.16)
    totalData.GetYaxis().SetTitleOffset(0.3)
    totalData.GetYaxis().SetRangeUser(0.8,1.2)
    if isPhiAnalysis: totalData.GetYaxis().SetRangeUser(0.5,1.5)
    totalData.GetYaxis().SetNdivisions(502,ROOT.kFALSE)
    totalData.GetXaxis().SetLabelSize(0.10)
    totalData.GetXaxis().SetTitleSize(0.12)
    totalData.GetXaxis().SetTitleOffset(1.0)
    totalData.GetXaxis().SetTitle(hstack[histo_name].GetXaxis().GetTitle())

    totalMC.SetTitle("")
    totalMC.SetFillStyle(3002)

    #totalData.GetXaxis().SetRangeUser(hstack[histo_name].GetXaxis().GetXmin(),hstack[histo_name].GetXaxis().GetXmax())
    axis = hstack[histo_name].GetXaxis()
    totalData.GetXaxis().SetRangeUser(
        axis.GetBinLowEdge(axis.GetFirst()),
        axis.GetBinUpEdge(axis.GetLast())
    )
    line_on_one = ROOT.TLine(totalData.GetXaxis().GetXmin(),1.,totalData.GetXaxis().GetXmax(),1.)
    line_on_one.SetLineColor(4)
    line_on_one.SetLineStyle(2)

    totalData.Draw("E1,X0")
    totalMC.Draw("sameE2")
    line_on_one.Draw("SAME")
    ################################################
    '''
    if isPhi and CAT == "preselection" :
        #output_dir = "/eos/user/e/eferrand/ZMesonGamma/CMSSW_10_6_27/src/ZMesonGammaAnalysis/ZTOMesonGamma/plots/Data/Phi/preselection/"
        output_dir = "/eos/user/e/eferrand/ZMesonGamma/CMSSW_10_6_27/src/ZMesonGammaAnalysis/ZTOMesonGamma/plots/Phi/bkg_preselection/"  
    elif isPhi and CAT == "BDT" :
        #output_dir = "/eos/user/e/eferrand/ZMesonGamma/CMSSW_10_6_27/src/ZMesonGammaAnalysis/ZTOMesonGamma/plots/Data/Phi/BDT/"
        output_dir = "/eos/user/e/eferrand/ZMesonGamma/CMSSW_10_6_27/src/ZMesonGammaAnalysis/ZTOMesonGamma/plots/Phi/bkg_BDT/"
    elif not isPhi and  CAT == "preselection" :
        #output_dir = "/eos/user/e/eferrand/ZMesonGamma/CMSSW_10_6_27/src/ZMesonGammaAnalysis/ZTOMesonGamma/plots/Data/Rho/preselection/"
        output_dir = "/eos/user/e/eferrand/ZMesonGamma/CMSSW_10_6_27/src/ZMesonGammaAnalysis/ZTOMesonGamma/plots/Rho/bkg_preselection/"
    elif not isPhi and  CAT == "BDT" :
        #output_dir = "/eos/user/e/eferrand/ZMesonGamma/CMSSW_10_6_27/src/ZMesonGammaAnalysis/ZTOMesonGamma/plots/Data/Rho/BDT/"
        output_dir = "/eos/user/e/eferrand/ZMesonGamma/CMSSW_10_6_27/src/ZMesonGammaAnalysis/ZTOMesonGamma/plots/Rho/bkg_BDT/"
    '''
    #output_dir = "/eos/user/g/gumoret/www/HZMesonGamma/latest_production/preselection_latest_production/"
    if not isTightSelection:
        if isPhiAnalysis:
            if isHAnalysis: 
                #output_dir = "/eos/user/e/eferrand/Work/CMSSW_15_0_6/src/HZMesonGammaAnalysis/HZMesonGamma/test/plots/H/Phi/Bkg_estimation_preselection/"
                output_dir = "/eos/user/e/eferrand/www/eferrand/HZMesonGamma/HPhi/"
            if isZAnalysis: 
                #output_dir = "/eos/user/e/eferrand/Work/CMSSW_15_0_6/src/HZMesonGammaAnalysis/HZMesonGamma/test/plots/Z/Phi/Bkg_estimation_preselection/"   
                output_dir = "/eos/user/e/eferrand/www/eferrand/HZMesonGamma/ZPhi/" 
        if isRhoAnalysis:
            if isHAnalysis: 
                #output_dir = "/eos/user/e/eferrand/Work/CMSSW_15_0_6/src/HZMesonGammaAnalysis/HZMesonGamma/test/plots/H/Rho/Bkg_estimation_preselection/"
                output_dir = "/eos/user/e/eferrand/www/eferrand/HZMesonGamma/HRho/"
            if isZAnalysis: 
                #output_dir = "/eos/user/e/eferrand/Work/CMSSW_15_0_6/src/HZMesonGammaAnalysis/HZMesonGamma/test/plots/Z/Rho/Bkg_estimation_preselection/"
                output_dir = "/eos/user/e/eferrand/www/eferrand/HZMesonGamma/ZRho/"
        if isKAnalysis:
            #output_dir = "/eos/user/e/eferrand/Work/CMSSW_15_0_6/src/HZMesonGammaAnalysis/HZMesonGamma/test/plots/H/Kst/Bkg_estimation_preselection/"
            output_dir = "/eos/user/e/eferrand/www/eferrand/HZMesonGamma/HKst/"
        if isDAnalysis:
            #output_dir = "/eos/user/e/eferrand/Work/CMSSW_15_0_6/src/HZMesonGammaAnalysis/HZMesonGamma/test/plots/H/Dst/Bkg_estimation_preselection/"
            output_dir = "/eos/user/e/eferrand/www/eferrand/HZMesonGamma/HDst/"

    if isTightSelection:
        if isPhiAnalysis:
            if isHAnalysis: 
                #output_dir = "/eos/user/e/eferrand/Work/CMSSW_15_0_6/src/HZMesonGammaAnalysis/HZMesonGamma/test/plots/H/Phi/Bkg_estimation_BDT/"
                output_dir = "/eos/user/e/eferrand/www/eferrand/HZMesonGamma/HPhi/"
            if isZAnalysis: 
                #output_dir = "/eos/user/e/eferrand/Work/CMSSW_15_0_6/src/HZMesonGammaAnalysis/HZMesonGamma/test/plots/Z/Phi/Bkg_estimation_BDT/"    
                output_dir = "/eos/user/e/eferrand/www/eferrand/HZMesonGamma/ZPhi/"
        if isRhoAnalysis:
            if isHAnalysis: 
                #output_dir = "/eos/user/e/eferrand/Work/CMSSW_15_0_6/src/HZMesonGammaAnalysis/HZMesonGamma/test/plots/H/Rho/Bkg_estimation_BDT/"
                output_dir = "/eos/user/e/eferrand/www/eferrand/HZMesonGamma/HRho/"
            if isZAnalysis: 
                #output_dir = "/eos/user/e/eferrand/Work/CMSSW_15_0_6/src/HZMesonGammaAnalysis/HZMesonGamma/test/plots/Z/Rho/Bkg_estimation_BDT/"
                output_dir = "/eos/user/e/eferrand/www/eferrand/HZMesonGamma/ZRho/"
        if isKAnalysis:
            #output_dir = "/eos/user/e/eferrand/Work/CMSSW_15_0_6/src/HZMesonGammaAnalysis/HZMesonGamma/test/plots/H/Kst/Bkg_estimation_BDT/"
            output_dir = "/eos/user/e/eferrand/www/eferrand/HZMesonGamma/HKst/"
        if isDAnalysis:
            #output_dir = "/eos/user/e/eferrand/Work/CMSSW_15_0_6/src/HZMesonGammaAnalysis/HZMesonGamma/test/plots/H/Dst/Bkg_estimation_BDT/"
            output_dir = "/eos/user/e/eferrand/www/eferrand/HZMesonGamma/HDst/"

    canvas[histo_name].SaveAs(output_dir + histo_name + ".pdf")
    canvas[histo_name].SaveAs(output_dir + histo_name + ".png")