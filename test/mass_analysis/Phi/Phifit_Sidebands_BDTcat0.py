import ROOT
import cmsstyle
import argparse

#####################################################
# This script takes the fit_Signal.py workspace and
# update it with a RooMultiPDF containing bkg models
# with their normalizations
#####################################################

#Supress the opening of many Canvas's
ROOT.gROOT.SetBatch(True)   

#INPUT and OUTPUT #############################################################################################
#Input
p = argparse.ArgumentParser(description='Select rootfile to plot')
p.add_argument('Decay_channel_option', help='Type <<Phi>> for Phi') #flag for bkg estimation
args = p.parse_args()

if args.Decay_channel_option == "Phi":
    CHANNEL = "Phi"
    print('H -> PhiGamma analysis')

#CMS-style plotting ---------------------------------------------------------------
cmsstyle.setCMSStyle()

# set the luminosity and the COM energy to show in the canvases
cmsstyle.SetLumi(108.95, run=None)
cmsstyle.SetEnergy(13.6)
iPeriod = 4
iPos = 11
#CMS_lumi.lumiTextSize = 0.7
#CMS_lumi.lumiTextOffset = 0.25
#CMS_lumi.cmsTextSize = 0.8
#CMS_lumi.cmsTextOffset = 0.4
#CMS_lumi.lumi_13TeV = "39.54 fb^{-1}" 

#Parameters of the PDF ---------------------------------------------------------------
xLowRange  = 110.
xHighRange = 140.
xSidLeft = 120.
xSidRight = 129.

mass = ROOT.RooRealVar("bosonMass","bosonMass",xLowRange,xHighRange,"GeV")
mass.setRange("LowSideband",xLowRange,xSidLeft)
mass.setRange("HighSideband",xSidRight,xHighRange)
mass.setRange("full",xLowRange,xHighRange)

#Initialize Chebychev pdfs
a_bkg = ROOT.RooRealVar("a_bkg_chebychev_"+CHANNEL+"_GFcat_bdt0","a_bkg",-1.,-3.,0.)
b_bkg = ROOT.RooRealVar("b_bkg_chebychev_"+CHANNEL+"_GFcat_bdt0","b_bkg",0.3,-3.,1.)
c_bkg = ROOT.RooRealVar("c_bkg_chebychev_"+CHANNEL+"_GFcat_bdt0","c_bkg",-0.01,-1.,1.)

a1_bkg = ROOT.RooRealVar("a1_bkg_chebychev_"+CHANNEL+"_GFcat_bdt0","a1_bkg",-1.,-3.,0.)
b1_bkg = ROOT.RooRealVar("b1_bkg_chebychev_"+CHANNEL+"_GFcat_bdt0","b1_bkg",0.3,-3.,1.)
c1_bkg = ROOT.RooRealVar("c1_bkg_chebychev_"+CHANNEL+"_GFcat_bdt0","c1_bkg",-0.01,-1.,1.)
d1_bkg = ROOT.RooRealVar("d1_bkg_chebychev_"+CHANNEL+"_GFcat_bdt0","d1_bkg",-0.05,-0.2,0.1)

a2_bkg = ROOT.RooRealVar("a2_bkg_chebychev_"+CHANNEL+"_GFcat_bdt0","a2_bkg",-1.,-15.,15.)
b2_bkg = ROOT.RooRealVar("b2_bkg_chebychev_"+CHANNEL+"_GFcat_bdt0","b2_bkg",-0.03,-1.,0.)
c2_bkg = ROOT.RooRealVar("c2_bkg_chebychev_"+CHANNEL+"_GFcat_bdt0","c2_bkg",-0.01,-1.,1.)

bkgPDF_chebychev  = ROOT.RooChebychev("chebychev_GFcat_bdt0_bkg","bkgPDF",mass,ROOT.RooArgList(a_bkg, b_bkg,c_bkg))
bkgPDF_chebychev_Nplus1 = ROOT.RooChebychev("chebychev_Nplus1_GFcat_bdt0_bkg","bkgPDF",mass,ROOT.RooArgList(a1_bkg,b1_bkg,c1_bkg,d1_bkg))
bkgPDF_chebychev_Nminus1 = ROOT.RooChebychev("chebychev_Nminus1_GFcat_bdt0_bkg","bkgPDF",mass,ROOT.RooArgList(a2_bkg, b2_bkg))

#Initialize an exponential pdf
e1_bkg = ROOT.RooRealVar("e1_bkg_exponential_"+CHANNEL+"_GFcat_bdt0","e1_bkg",-0.0031,-1.,-0.00001)
f_bkg = ROOT.RooRealVar("f_bkg_exponential_"+CHANNEL+"_GFcat_bdt0","f_bkg",0.05,0.,0.9)
bkgPDF_exponential = ROOT.RooExponential("exponential_GFcat_bdt0_bkg","bkgPDF",mass,e1_bkg)

bkgPDF_chebyplusexp = ROOT.RooAddPdf("chebyplusexp_GFcat_bdt0_bkg","bkgPDF",ROOT.RooArgSet(bkgPDF_exponential,bkgPDF_chebychev_Nminus1),ROOT.RooArgList(f_bkg))
#if CHANNEL == "Phi": bkgPDF_exponential = ROOT.RooExponential("exponential_GFcat_bdt0_bkg","bkgPDF",mass,e1_bkg)

#Initialize a Bernstein pdf
#bern_c0 = ROOT.RooRealVar("c0_bkg_bernstein_"+CHANNEL+"_GFcat_bdt0", 'bern_c0', 0.05)#0.05, 0.,0.1)
#bern_c1 = ROOT.RooRealVar("c1_bkg_bernstein_"+CHANNEL+"_GFcat_bdt0", 'bern_c1', 0.01, 0.,1.)
#bern_c2 = ROOT.RooRealVar("c2_bkg_bernstein_"+CHANNEL+"_GFcat_bdt0", 'bern_c2', 0.01, 0.,1.)
#bern_c3 = ROOT.RooRealVar("c3_bkg_bernstein_"+CHANNEL+"_GFcat_bdt0", 'bern_c3', 0.05, 0.,1.)
#bern_c4 = ROOT.RooRealVar("c4_bkg_bernstein_"+CHANNEL+"_GFcat_bdt0", 'bern_c4', 0.05, 0., 5.)
#bern_c5 = ROOT.RooRealVar("c5_bkg_bernstein_"+CHANNEL+"_GFcat_bdt0", 'bern_c5', 1e-2, 0., 0.1)
#bkgPDF_bernstein = ROOT.RooBernstein("bernstein_GFcat_bdt0_bkg", "bkgPDF", mass, ROOT.RooArgList(bern_c0,bern_c1,bern_c2,bern_c3))


#Input file and tree ---------------------------------------------------------------
fileInput = ROOT.TFile("./SR_HPhi2024_ORTrigger_BDTCat0_Data.root")
fileInput.cd()
tree = fileInput.Get("tree_output")

h_mass = ROOT.TH1F("h_mass","h_mass", int(xHighRange - xLowRange), xLowRange, xHighRange)

nentries_histo = tree.GetEntriesFast()
print('nentries_histo = ',nentries_histo)

for jentry in range(nentries_histo):
    ientry = tree.LoadTree( jentry )
    if ientry < 0:
        break
    nb = tree.GetEntry(jentry)
    if nb <= 0:
        print('nb < 0')
        continue

    h_mass.Fill(tree.bosonMass, tree._eventWeight)

#Retrieve observed_data from the tree, insert the variable also ---------------------------------------------------------------
observed_data = ROOT.RooDataSet("observed_data","observed_data",ROOT.RooArgSet(mass),ROOT.RooFit.Import(tree))
#observed_data = ROOT.RooDataHist("observed_data","observed_data",ROOT.RooArgList(mass),h_mass)
nEntries = observed_data.numEntries() 
print('nEntries = ',nEntries)

#Give the blind range ------------------------------------------------------------------------------------------------------------------------
data_blinded = observed_data.reduce(f'bosonMass < {xSidLeft} || bosonMass > {xSidRight}')

#Do the fit ------------------------------------------------------------------------------------------------------------------------------
fitResult_chebychev   = bkgPDF_chebychev.fitTo(data_blinded,ROOT.RooFit.Save(),ROOT.RooFit.Range("LowSideband,HighSideband"))
#fitResult_bernstein   = bkgPDF_bernstein.fitTo(data_blinded,ROOT.RooFit.Save(),ROOT.RooFit.Range("LowSideband,HighSideband"))
fitResult_exponential = bkgPDF_chebyplusexp.fitTo(data_blinded,ROOT.RooFit.Save(),ROOT.RooFit.Range("LowSideband,HighSideband"))
fitResult_chebychev_Nplus1  = bkgPDF_chebychev_Nplus1.fitTo(data_blinded,ROOT.RooFit.Save(),ROOT.RooFit.Range("LowSideband,HighSideband"))

#ROOT.RooFit.Range("LowSideband,HighSideband")
with open("fit_params_Phi_bdt0.txt", "w") as f:
    f.write ("************ FIT RESULTS CHEBYCHEV 3rd DEG \n")
    pars = fitResult_chebychev.floatParsFinal()
    for p in pars:
        f.write(f"{p.GetName()}: {p.getVal():.6g} +/- {p.getError():.6g}\n")
    f.write ("************ FIT RESULTS CHEBYCHEV 2nd DEG + EXPONENT \n")
    pars = fitResult_exponential.floatParsFinal()
    for p in pars:
        f.write(f"{p.GetName()}: {p.getVal():.6g} +/- {p.getError():.6g}\n")
    f.write ("************ FIT RESULTS CHEBYCHEV 4th DEG \n")
    pars = fitResult_chebychev_Nplus1.floatParsFinal()
    for p in pars:
        f.write(f"{p.GetName()}: {p.getVal():.6g} +/- {p.getError():.6g}\n")


#Do the F-test ------------------------------------------------------------------------------------------------------------------------------
print('################## F-TEST')
print('minNll = ', fitResult_chebychev.minNll())
print('2Delta_minNll = ', 2*(19265.2886079-fitResult_chebychev.minNll())) # If 2*(NLL(N)-NLL(N+1)) > 3.85 -> N+1 is significant improvement
print('##################')

#Plot ------------------------------------------------------------------------------------------------------------------------
canvas_chebychev = ROOT.TCanvas()
canvas_chebychev.cd()

#Chebychev frame
xframe_chebychev = mass.frame(30)

data_blinded.plotOn(xframe_chebychev)
bkgPDF_chebychev.plotOn(xframe_chebychev,ROOT.RooFit.NormRange("LowSideband,HighSideband"),ROOT.RooFit.Range("LowSideband,HighSideband"),ROOT.RooFit.Name("bkgPDF_chebychev"),ROOT.RooFit.LineColor(ROOT.kBlue))
xframe_chebychev.SetTitle("#sqrt{s} = 13 TeV       lumi = 108.95/fb")
xframe_chebychev.GetXaxis().SetTitle("m_{M,#gamma} [GeV]")
xframe_chebychev.SetMaximum(1.3*xframe_chebychev.GetMaximum())
#bkgPDF_chebychev.paramOn(xframe_chebychev,ROOT.RooFit.Layout(0.45,0.94,0.91),ROOT.RooFit.Format("NEU",ROOT.RooFit.AutoPrecision(1))) #,ROOT.RooFit.Layout(0.65,0.90,0.90)
#xframe_chebychev.getAttText().SetTextSize(0.02)
#xframe_chebychev.Draw() #remember to draw the frame before the legend initialization to fill the latter correctly

#Calculate Chi square and parameters 
nParam_cheby = fitResult_chebychev.floatParsFinal().getSize()
chi2_cheby = xframe_chebychev.chiSquare()#Returns chi2. Remember to remove the option XErrorSize(0) from data.PlotOn
my_ndof = int(xSidLeft-xLowRange+xHighRange-xSidRight) - nParam_cheby
cut_chi2_cheby = "{:.2f}".format(chi2_cheby*my_ndof) #Crop the chi2 to 2 decimal digits
print('Chi square cheby = ',chi2_cheby)
print('n param cheby = ',nParam_cheby)
print('')

leg1 = ROOT.TLegend(0.5,0.52,0.72,0.90) #right positioning
leg1.SetHeader(" ")
leg1.SetNColumns(1)
leg1.SetFillColorAlpha(0,0.)
leg1.SetBorderSize(0)
leg1.SetLineColor(1)
leg1.SetLineStyle(1)
leg1.SetLineWidth(1)
leg1.SetFillStyle(1001)
leg1.SetTextColor(ROOT.kBlue)
leg1.AddEntry(cut_chi2_cheby,"#chi^{2}/ndof = " + cut_chi2_cheby + " / " + str(my_ndof),"brNDC")

#leg1.Draw()

#CMS_lumi.CMS_lumi(canvas_chebychev, iPeriod, iPos) #Print integrated lumi and energy information

#canvas_chebychev.SaveAs("/eos/user/c/covarell/www/AN-26-106/Phi_sidebands_GFcat_bdt0_chebychev.pdf")
#canvas_chebychev.SaveAs("/eos/user/c/covarell/www/AN-26-106/Phi_sidebands_GFcat_bdt0_chebychev.png")


#Bernstein frame
#canvas_bernstein = ROOT.TCanvas()
#canvas_bernstein.cd()

#xframe_bernstein = mass.frame(30)

#data_blinded.plotOn(xframe_bernstein)
#bkgPDF_bernstein.plotOn(xframe_bernstein,ROOT.RooFit.NormRange("LowSideband,HighSideband"),ROOT.RooFit.Range("LowSideband,HighSideband"),ROOT.RooFit.Name("bkgPDF_bernstein"), ROOT.RooFit.LineColor(ROOT.kGreen))
#xframe_bernstein.SetTitle("#sqrt{s} = 13 TeV       lumi = 108.95/fb")
#xframe_bernstein.GetXaxis().SetTitle("m_{ditrk,#gamma} [GeV]")
#xframe_bernstein.SetMaximum(1.3*xframe_bernstein.GetMaximum())
#bkgPDF_bernstein.paramOn(xframe_bernstein,ROOT.RooFit.Layout(0.45,0.94,0.91),ROOT.RooFit.Format("NEU",ROOT.RooFit.AutoPrecision(1))) #,ROOT.RooFit.Layout(0.65,0.90,0.90)
#xframe_bernstein.getAttText().SetTextSize(0.02)
#xframe_bernstein.Draw() #remember to draw the frame before the legend initialization to fill the latter correctly

#nParam_bern = fitResult_bernstein.floatParsFinal().getSize()
#chi2_bern = xframe_bernstein.chiSquare()#Returns chi2. Remember to remove the option XErrorSize(0) from data.PlotOn
#my_ndof = int(xSidLeft-xLowRange+xHighRange-xSidRight) - nParam_bern
#cut_chi2_bern = "{:.2f}".format(chi2_bern*my_ndof) #Crop the chi2 to 2 decimal digits
#print('Chi square bern = ',chi2_bern)
#print('n param bern = ',nParam_bern)

#leg2 = ROOT.TLegend(0.5,0.52,0.72,0.80) #right positioning
#leg2.SetHeader(" ")
#leg2.SetNColumns(1)
#leg2.SetFillColorAlpha(0,0.)
#leg2.SetBorderSize(0)
#leg2.SetLineColor(1)
#leg2.SetLineStyle(1)
#leg2.SetLineWidth(1)
#leg2.SetFillStyle(1001)
#leg2.AddEntry(cut_chi2_bern,"#chi^{2}/ndof = " + cut_chi2_bern + " / " + str(my_ndof),"brNDC")

#leg2.Draw()

#CMS_lumi.CMS_lumi(canvas_bernstein, iPeriod, iPos) #Print integrated lumi and energy information

#canvas_bernstein.SaveAs("/eos/user/c/covarell/www/AN-26-106/Phi_sidebands_GFcat_bdt0_bernstein.pdf")
#canvas_bernstein.SaveAs("/eos/user/c/covarell/www/AN-26-106/Phi_sidebands_GFcat_bdt0_bernstein.png")

#Exponential frame
#canvas_exponential = ROOT.TCanvas()
#canvas_exponential.cd()

xframe_exponential = mass.frame(30)

data_blinded.plotOn(xframe_exponential)
bkgPDF_chebyplusexp.plotOn(xframe_chebychev,ROOT.RooFit.Range("LowSideband,HighSideband"),ROOT.RooFit.Name("bkgPDF_chebyplusexp"), ROOT.RooFit.LineColor(ROOT.kRed),ROOT.RooFit.LineStyle(ROOT.kDashed))
bkgPDF_chebyplusexp.plotOn(xframe_exponential,ROOT.RooFit.Range("LowSideband,HighSideband"),ROOT.RooFit.Name("bkgPDF_chebyplusexp"), ROOT.RooFit.LineColor(ROOT.kRed))
xframe_exponential.SetTitle("#sqrt{s} = 13 TeV       lumi = 108.95/fb")
xframe_exponential.GetXaxis().SetTitle("m_{ditrk,#gamma} [GeV]")
xframe_exponential.SetMaximum(1.3*xframe_exponential.GetMaximum())
bkgPDF_chebyplusexp.paramOn(xframe_exponential,ROOT.RooFit.Layout(0.45,0.94,0.91),ROOT.RooFit.Format("NEU",ROOT.RooFit.AutoPrecision(1))) #,ROOT.RooFit.Layout(0.65,0.90,0.90)
xframe_exponential.getAttText().SetTextSize(0.02)
#xframe_exponential.Draw() #remember to draw the frame before the legend initialization to fill the latter correctly

nParam_exp = fitResult_exponential.floatParsFinal().getSize()
chi2_exp = xframe_exponential.chiSquare()#Returns chi2. Remember to remove the option XErrorSize(0) from data.PlotOn
my_ndof = int(xSidLeft-xLowRange+xHighRange-xSidRight) - nParam_exp
cut_chi2_exp = "{:.2f}".format(chi2_exp*my_ndof) #Crop the chi2 to 2 decimal digits
print('Chi square exp = ',chi2_exp)
print('n param exp = ',nParam_exp)

leg2 = ROOT.TLegend(0.5,0.62,0.72,0.90) #right positioning
leg2.SetHeader(" ")
leg2.SetNColumns(1)
leg2.SetFillColorAlpha(0,0.)
leg2.SetBorderSize(0)
leg2.SetLineColor(2)
leg2.SetLineStyle(1)
leg2.SetLineWidth(1)
leg2.SetFillStyle(1001)
leg2.SetTextColor(ROOT.kRed);
leg2.AddEntry(cut_chi2_exp,"#chi^{2}/ndof = " + cut_chi2_exp + " / " + str(my_ndof),"brNDC")

#leg2.Draw()

#CMS_lumi.CMS_lumi(canvas_exponential, iPeriod, iPos) #Print integrated lumi and energy information

#canvas_exponential.SaveAs("/eos/user/c/covarell/www/AN-26-106/Phi_sidebands_GFcat_bdt0_chebyplusexp.pdf")
#canvas_exponential.SaveAs("/eos/user/c/covarell/www/AN-26-106/Phi_sidebands_GFcat_bdt0_chebyplusexp.png")


#Plot ------------------------------------------------------------------------------------------------------------------------
#canvas_chebychev_Nplus1 = ROOT.TCanvas()
#canvas_chebychev_Nplus1.cd()

#chebychev_Nplus1 frame
xframe_chebychev_Nplus1 = mass.frame(30)

data_blinded.plotOn(xframe_chebychev_Nplus1)
bkgPDF_chebychev_Nplus1.plotOn(xframe_chebychev,ROOT.RooFit.NormRange("LowSideband,HighSideband"),ROOT.RooFit.Range("LowSideband,HighSideband"),ROOT.RooFit.Name("bkgPDF_chebychev_Nplus1"),ROOT.RooFit.LineColor(ROOT.kGreen),ROOT.RooFit.LineStyle(ROOT.kDotted))
bkgPDF_chebychev_Nplus1.plotOn(xframe_chebychev_Nplus1,ROOT.RooFit.NormRange("LowSideband,HighSideband"),ROOT.RooFit.Range("LowSideband,HighSideband"),ROOT.RooFit.Name("bkgPDF_chebychev_Nplus1"),ROOT.RooFit.LineColor(ROOT.kGreen))
xframe_chebychev_Nplus1.SetTitle("#sqrt{s} = 13 TeV       lumi = 108.95/fb")
xframe_chebychev_Nplus1.GetXaxis().SetTitle("m_{ditrk,#gamma} [GeV]")
xframe_chebychev_Nplus1.SetMaximum(1.3*xframe_chebychev_Nplus1.GetMaximum())
bkgPDF_chebychev_Nplus1.paramOn(xframe_chebychev_Nplus1,ROOT.RooFit.Layout(0.45,0.94,0.91),ROOT.RooFit.Format("NEU",ROOT.RooFit.AutoPrecision(1))) #,ROOT.RooFit.Layout(0.65,0.90,0.90)
xframe_chebychev_Nplus1.getAttText().SetTextSize(0.02)
xframe_chebychev.Draw() #remember to draw the frame before the legend initialization to fill the latter correctly

#Calculate Chi square and parameters 
nParam_cheby = fitResult_chebychev_Nplus1.floatParsFinal().getSize()
chi2_cheby = xframe_chebychev_Nplus1.chiSquare()#Returns chi2. Remember to remove the option XErrorSize(0) from data.PlotOn
my_ndof = int(xSidLeft-xLowRange+xHighRange-xSidRight) - nParam_cheby
cut_chi2_cheby = "{:.2f}".format(chi2_cheby*my_ndof) #Crop the chi2 to 2 decimal digits
print('Chi square cheby = ',chi2_cheby)
print('n param cheby = ',nParam_cheby)
print('')

leg3 = ROOT.TLegend(0.5,0.72,0.72,0.90) #right positioning
leg3.SetHeader(" ")
leg3.SetNColumns(1)
leg3.SetFillColorAlpha(0,0.)
leg3.SetBorderSize(0)
leg3.SetLineColor(1)
leg3.SetLineStyle(1)
leg3.SetLineWidth(1)
leg3.SetFillStyle(1001)
leg3.SetTextColor(ROOT.kGreen)
leg3.AddEntry(cut_chi2_cheby,"#chi^{2}/ndof = " + cut_chi2_cheby + " / " + str(my_ndof),"brNDC")

leg1.Draw()
leg2.Draw()
leg3.Draw()

#CMS_lumi.CMS_lumi(canvas_chebychev_Nplus1, iPeriod, iPos) #Print integrated lumi and energy information

canvas_chebychev.SaveAs("/eos/user/c/covarell/www/AN-26-106/Phi_sidebands_GFcat_bdt0_all.pdf")
canvas_chebychev.SaveAs("/eos/user/c/covarell/www/AN-26-106/Phi_sidebands_GFcat_bdt0_all.png")


# Multipdf ------------------------------------------------------------------------------------------------------------------------------
a_bkg.setConstant(True);
b_bkg.setConstant(True);
c_bkg.setConstant(True);
e1_bkg.setConstant(True);
a1_bkg.setConstant(True);
b1_bkg.setConstant(True);
c1_bkg.setConstant(True);
d1_bkg.setConstant(True);
a2_bkg.setConstant(True);
b2_bkg.setConstant(True);
c2_bkg.setConstant(True);
f_bkg.setConstant(True);

#bern_c0.setConstant(True);
#bern_c1.setConstant(True);
#bern_c2.setConstant(True);
#bern_c3.setConstant(True);
#bern_c4.setConstant(True);

cat = ROOT.RooCategory("pdf_index_GFcat_bdt0","Index of Pdf which is active")
mypdfs = ROOT.RooArgList()
mypdfs.add(bkgPDF_chebychev)
#mypdfs.add(bkgPDF_bernstein)
mypdfs.add(bkgPDF_chebyplusexp)
mypdfs.add(bkgPDF_chebychev_Nplus1)

multipdf = ROOT.RooMultiPdf("multipdf_"+CHANNEL+"_GFcat_bdt0_bkg","All Pdfs",cat,mypdfs)

#norm     = nEntries #fileInput.Get("h_InvMass_TwoTrk_Photon").Integral() #get the normalization of ggH signal (area under ggH signal)
obs = ROOT.RooArgSet(mass)

integral_left = bkgPDF_chebychev.createIntegral(obs,ROOT.RooFit.NormSet(obs),ROOT.RooFit.Range("LowSideband")).getVal()
integral_right = bkgPDF_chebychev.createIntegral(obs,ROOT.RooFit.NormSet(obs),ROOT.RooFit.Range("HighSideband")).getVal()

fraction_SB = integral_left + integral_right
nEvents_SB = data_blinded.numEntries()

norm = nEvents_SB / fraction_SB

print("Events in sidebands =", nEvents_SB)
print("Sideband fraction   =", fraction_SB)
print("Expected full yield =", norm)

bkg_norm = ROOT.RooRealVar(multipdf.GetName()+ "_norm", multipdf.GetName()+ "_norm", norm,0.5*norm, 2*norm)

print('************************************** n. events = ',nEntries)
#create Workspace ------------------------------------------------------------------------------------------------------------------------------

workspace = ROOT.RooWorkspace("workspace_STAT_"+CHANNEL+"_GFcat_bdt0_2024")
#getattr(workspace,'import')(bkgPDF_chebychev)
#getattr(workspace,'import')(bkgPDF_bernstein)

#workspace = inputWS.Get("workspace_STAT_"+CHANNEL+"_GFcat_bdt0_2024")
#getattr(workspace,'import')(bkgPDF_chebychev)
#getattr(workspace,'import')(bkgPDF_bernstein)
#getattr(workspace,'import')(bkgPDF_chebyplusexp)
getattr(workspace,'import')(cat)
getattr(workspace,'import')(multipdf)
getattr(workspace,'import')(observed_data)
getattr(workspace,'import')(bkg_norm)
print('integral BKG',bkg_norm.getVal())
#workspace.Print()

inputWS = ROOT.TFile("workspaces/workspace_STAT_"+CHANNEL+"_GFcat_bdt0_2024.root","RECREATE") #there's only one ws for both ggH and VBF 
inputWS.cd()
#fOut = ROOT.TFile("workspaces/ws_sidebands.root","RECREATE")
#fOut = ROOT.TFile("workspaces/workspace_STAT_"+CHANNEL+"_GFcat_bdt0_2024.root","UPDATE")
#fOut.cd()
workspace.Write()
#print('-------------------------------------------"
#print('Final print to check the workspace update:"
#workspace.Print()
inputWS.Close()


