#!/usr/bin/env python3

import sys
import ROOT

ROOT.gStyle.SetOptStat(0)

if len(sys.argv) != 8:
    print("Usage: compare_llh_scans.py file1.root file2.root output.pdf")
    sys.exit(1)

f1 = ROOT.TFile.Open(sys.argv[1])
f2 = ROOT.TFile.Open(sys.argv[2])
f3 = ROOT.TFile.Open(sys.argv[3])
f4 = ROOT.TFile.Open(sys.argv[4])
f5 = ROOT.TFile.Open(sys.argv[5])
f6 = ROOT.TFile.Open(sys.argv[6])

out = sys.argv[7]

ROOT.gROOT.SetBatch(True)

keep_osc_param = [
    "sin2th_12_sam",
    "sin2th_23_sam",
    "sin2th_13_sam",
    "delm2_12_sam",
    "delm2_23_sam",
    "delta_cp_sam"
]

def is_osc_param(name):
    name_low = name.lower()
    return any(k in name_low for k in keep_osc_param)

def get_hists(directory):
    hists = {}

    for key in directory.GetListOfKeys():
        obj = key.ReadObj()
        name =  key.GetName()

        if obj.InheritsFrom("TH1"):
            if is_osc_param(name):
                hists[name] = obj.Clone(name + "_clone")

        elif obj.InheritsFrom("TDirectory"):
            hists.update(get_hists(obj))

    return hists


h1s = get_hists(f1)
h2s = get_hists(f2)
h3s = get_hists(f3)
h4s = get_hists(f4)
h5s = get_hists(f5)
h6s = get_hists(f6)

c = ROOT.TCanvas("c", "LLH comparison", 1200, 800)
c.Print(out + "[")

for name in h1s:
    if name not in h3s:
        continue

    h1 = h1s[name]
    h2 = h2s[name]
    h3 = h3s[name]
    h4 = h4s[name]
    h5 = h5s[name]
    h6 = h6s[name]

    ymin = min(h1.GetMinimum(),h2.GetMinimum(),h3.GetMinimum(),h4.GetMinimum(),h5.GetMinimum(),h6.GetMinimum())
    ymax = max(h1.GetMaximum(),h2.GetMaximum(),h3.GetMaximum(),h4.GetMaximum(),h5.GetMaximum(), h6.GetMaximum())

    margin = 0.05 * (ymax - ymin + 1e-9)

    # plot style
    h1.SetLineColor(ROOT.kBlue)
    h1.SetLineWidth(2)
    
    h2.SetLineColor(ROOT.kGreen)
    h2.SetLineWidth(2)

    h3.SetLineColor(ROOT.kCyan)
    h3.SetLineWidth(2)
    
    h4.SetLineColor(ROOT.kOrange)
    h4.SetLineWidth(2)
    
    h5.SetLineColor(ROOT.kBlack)
    h5.SetLineWidth(2)

    h6.SetLineColor(ROOT.kRed)
    h6.SetLineWidth(2)
   # h1.SetMinimum(ymin - margin)
    h1.SetMinimum(0)
    h1.SetMaximum(ymax + margin)
    h2.SetMinimum(0)
    h2.SetMaximum(ymax + margin)
    h3.SetMinimum(0)
    h3.SetMaximum(ymax + margin)
    h4.SetMinimum(0)
    h4.SetMaximum(ymax + margin)
    h5.SetMinimum(0)
    h5.SetMaximum(ymax + margin)
    h6.SetMinimum(0)
    h6.SetMaximum(ymax + margin)
    c.Clear()

    h1.Draw("HIST")
    h2.Draw("HIST SAME")
    h3.Draw("HIST SAME")
    h4.Draw("HIST SAME")
    h5.Draw("HIST SAME")
    h6.Draw("HIST SAME")

    h1.SetTitle("Sample LLH"+ ";" + name+ ";-2(ln L_{sample})")


    leg = ROOT.TLegend(0.15, 0.75, 0.35, 0.89)
    leg.AddEntry(h1, "4 RecoY Theta 23 = 0.452", "l")
    leg.AddEntry(h2, "4 RecoY Theta 23 = 0.47", "l")
    leg.AddEntry(h3, "4 RecoY Theta 23 = 0.5", "l")
    leg.AddEntry(h4, "4 RecoY Theta 23 = 0.52", "l")
    leg.AddEntry(h5, "4 RecoY Theta 23 = 0.54", "l")
    leg.AddEntry(h6, "4 RecoY Theta 23 = 0.56", "l")
    leg.Draw()

    c.Print(out)

c.Print(out + "]")

print("Saved:", out)
