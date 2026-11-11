#include "RooCrystalBall.h"
#include "TLatex.h"
#include "RooDataHist.h"
#include "RooFit.h"
#include "RooFitResult.h"
#include "RooFormulaVar.h"
#include "RooAbsData.h"
#include "RooPlot.h"
#include "RooRealVar.h"
#include "RooWorkspace.h"

#include "TFile.h"
#include "TCanvas.h"
#include "TAxis.h"
#include "TPaveText.h"
#include "TH1.h"
#include "TROOT.h"
#include "TStyle.h"
#include "TSystem.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <regex>
#include <string>
#include <vector>

using namespace RooFit;

namespace {

// Use fixed 30 GeV bins only when drawing the fitted templates.  The DSCB fit
// itself still uses the original RooDataHist binning.
constexpr double kPlotBinWidth = 30.0;

struct TemplateSpec {
    const char *histName;
    const char *label;
};

struct FitParams {
    double yield = 0.0;
    double x0 = 0.0;
    double sigmaL = 0.0;
    double sigmaR = 0.0;
    double alphaL = 0.0;
    double nL = 0.0;
    double alphaR = 0.0;
    double nR = 0.0;
    int status = -999;
};

double integralInRange(const TH1 *hist, double xmin, double xmax)
{
    const int firstBin = hist->GetXaxis()->FindBin(xmin);
    const int lastBin = hist->GetXaxis()->FindBin(xmax);
    return hist->Integral(firstBin, lastBin);
}

double peakInRange(const TH1 *hist, double xmin, double xmax)
{
    const int firstBin = hist->GetXaxis()->FindBin(xmin);
    const int lastBin = hist->GetXaxis()->FindBin(xmax);

    int maxBin = firstBin;
    double maxContent = hist->GetBinContent(firstBin);
    for (int bin = firstBin + 1; bin <= lastBin; ++bin) {
        if (hist->GetBinContent(bin) > maxContent) {
            maxContent = hist->GetBinContent(bin);
            maxBin = bin;
        }
    }
    return hist->GetBinCenter(maxBin);
}

void saveFitPlot(RooRealVar &x,
                 RooDataHist &data,
                 RooCrystalBall &dscb,
                 const TemplateSpec &spec,
                 double xminFit,
                 double xmaxFit,
                 RooRealVar &mean,
                 RooRealVar &sigmaL,
                 RooRealVar &sigmaR,
                 RooRealVar &alphaL,
                 RooRealVar &nL,
                 RooRealVar &alphaR,
                 RooRealVar &nR,
                 int signalMass,
                 const TString &outputDirectory,
                 const TString &plotSuffix)
{
    TCanvas canvas((std::string("c_fit_") + spec.histName).c_str(),
                   Form("DSCB Fit %s", spec.label), 900, 700);
    canvas.SetFrameLineWidth(3);
    canvas.SetLineWidth(2);
    canvas.SetTicks(1, 1);
    canvas.SetLeftMargin(0.12);
    canvas.SetRightMargin(0.05);
    canvas.SetBottomMargin(0.12);
    canvas.SetTopMargin(0.09);

    // Use the largest symmetric interval around the tested mass that remains
    // inside the fit range and consists entirely of 30 GeV bins.
    const double availableHalfWidth =
        std::min(signalMass - xminFit, xmaxFit - signalMass);
    const int halfPlotBins =
        static_cast<int>(std::floor(availableHalfWidth / kPlotBinWidth));
    const int plotBins = 2 * halfPlotBins;
    const double displayHalfWidth = halfPlotBins * kPlotBinWidth;
    const double displayMin = signalMass - displayHalfWidth;
    const double displayMax = signalMass + displayHalfWidth;

    // Thesis-style plots use compact in-frame annotations rather than a title
    // above the plotting area.
    // RooFit treats Title("") as a request for its automatic "A RooPlot of"
    // title. A single blank character suppresses that fallback visibly.
    RooPlot *frame = x.frame(Range(displayMin, displayMax),
                             Bins(plotBins), Title(" "));
    data.plotOn(frame, Name("data"),
                Binning(plotBins),
                DataError(RooAbsData::SumW2),
                MarkerStyle(20),
                MarkerSize(0.8),
                MarkerColor(kBlack),
                LineColor(kBlack));

    dscb.plotOn(frame, Name("dscb"),
                Range("fitRange"),
                NormRange("fitRange"),
                LineColor(kRed),
                LineWidth(3));

    frame->GetXaxis()->SetTitle("m_{#gamma j} [GeV]");
    frame->GetYaxis()->SetTitle("Expected events / 30 GeV");
    frame->GetXaxis()->SetTitleSize(0.048);
    frame->GetYaxis()->SetTitleSize(0.048);
    frame->GetXaxis()->SetLabelSize(0.042);
    frame->GetYaxis()->SetLabelSize(0.042);
    frame->GetXaxis()->SetTitleOffset(1.00);
    frame->GetYaxis()->SetTitleOffset(1.10);
    frame->GetXaxis()->SetRangeUser(displayMin, displayMax);
    frame->SetMinimum(0.0);
    frame->Draw();

    const double chi2 = frame->chiSquare("dscb", "data", 7);

    TPaveText text(0.15, 0.48, 0.45, 0.81, "NDC");
    text.SetBorderSize(0);
    text.SetFillStyle(0);
    text.SetTextAlign(12);
    text.SetTextSize(0.03);
    text.AddText(Form("Mean = %.1f #pm %.1f", mean.getVal(), mean.getError()));
    text.AddText(Form("#sigma_{L} = %.1f #pm %.1f", sigmaL.getVal(), sigmaL.getError()));
    text.AddText(Form("#sigma_{R} = %.1f #pm %.1f", sigmaR.getVal(), sigmaR.getError()));
    text.AddText(Form("#alpha_{L} = %.2f #pm %.2f", alphaL.getVal(), alphaL.getError()));
    text.AddText(Form("n_{L} = %.2f #pm %.2f", nL.getVal(), nL.getError()));
    text.AddText(Form("#alpha_{R} = %.2f #pm %.2f", alphaR.getVal(), alphaR.getError()));
    text.AddText(Form("n_{R} = %.2f #pm %.2f", nR.getVal(), nR.getError()));
    text.AddText(Form("#chi^{2}/N_{dof} = %.4f", chi2));
    text.Draw();

    TLatex massLabel;
    massLabel.SetNDC();
    massLabel.SetTextFont(42);
    massLabel.SetTextAlign(31);
    massLabel.SetTextSize(0.045);
    massLabel.DrawLatex(0.88, 0.82,
                        Form("c* = %.1f TeV", signalMass / 1000.0));

    const TString plotName = gSystem->ConcatFileName(
        outputDirectory,
        (std::string("DSCB_fit_paramSyst_") + spec.histName + plotSuffix.Data() + ".pdf").c_str());
        {
            gPad->Update();
            if (auto *statsBox = gPad->GetPrimitive("stats")) statsBox->Delete();
            TLatex privateWorkLabel;
            privateWorkLabel.SetNDC();
            privateWorkLabel.SetTextAlign(11);
            privateWorkLabel.SetTextFont(62);
            privateWorkLabel.SetTextSize(0.052);
            privateWorkLabel.DrawLatex(0.12, 0.94, "CMS");
            privateWorkLabel.SetTextFont(52);
            privateWorkLabel.SetTextSize(0.043);
            privateWorkLabel.DrawLatex(0.215, 0.94, "Private work (Simulation)");
            privateWorkLabel.SetTextFont(42);
            privateWorkLabel.SetTextAlign(31);
            privateWorkLabel.SetTextSize(0.043);
            privateWorkLabel.DrawLatex(0.95, 0.94, "41.8 fb^{-1} (13 TeV)");
        }
    canvas.SaveAs(plotName);
    delete frame;
}

FitParams fitTemplate(TFile &inputFile,
                      RooRealVar &x,
                      const TemplateSpec &spec,
                      double xminFit,
                      double xmaxFit,
                      int signalMass,
                      const TString &outputDirectory,
                      const TString &plotSuffix)
{
    FitParams result;

    TH1 *hist = dynamic_cast<TH1*>(inputFile.Get(spec.histName));
    if (!hist) {
        std::cerr << "ERROR: missing histogram " << spec.histName << std::endl;
        return result;
    }

    result.yield = integralInRange(hist, xminFit, xmaxFit);
    if (result.yield <= 0.0) {
        std::cerr << "ERROR: non-positive fitted yield for " << spec.histName
                  << ": " << result.yield << std::endl;
        return result;
    }

    const double peak = peakInRange(hist, xminFit, xmaxFit);
    const std::string tag = spec.histName;

    RooDataHist data(("data_" + tag).c_str(), ("data_" + tag).c_str(),
                     RooArgList(x), hist);

    RooRealVar mean(("mean_" + tag).c_str(), "mean", peak, xminFit, xmaxFit);
    RooRealVar sigmaL(("sigmaL_" + tag).c_str(), "sigmaL", 50.0, 1.0, 250.0);
    RooRealVar sigmaR(("sigmaR_" + tag).c_str(), "sigmaR", 50.0, 1.0, 250.0);
    RooRealVar alphaL(("alphaL_" + tag).c_str(), "alphaL", 1.5, 0.05, 10.0);
    RooRealVar nL(("nL_" + tag).c_str(), "nL", 5.0, 0.05, 50.0);
    RooRealVar alphaR(("alphaR_" + tag).c_str(), "alphaR", 1.5, 0.05, 10.0);
    RooRealVar nR(("nR_" + tag).c_str(), "nR", 5.0, 0.05, 50.0);

    RooCrystalBall dscb(("dscb_" + tag).c_str(), "Double-Sided Crystal Ball",
                        x, mean, sigmaL, sigmaR,
                        alphaL, nL, alphaR, nR);

    RooFitResult *fitResult = dscb.fitTo(data,
                                         Range("fitRange"),
                                         SumW2Error(kTRUE),
                                         Save(kTRUE),
                                         PrintLevel(-1));

    result.status = fitResult ? fitResult->status() : -999;
    result.x0 = mean.getVal();
    result.sigmaL = sigmaL.getVal();
    result.sigmaR = sigmaR.getVal();
    result.alphaL = alphaL.getVal();
    result.nL = nL.getVal();
    result.alphaR = alphaR.getVal();
    result.nR = nR.getVal();

    saveFitPlot(x, data, dscb, spec, xminFit, xmaxFit,
                mean, sigmaL, sigmaR, alphaL, nL, alphaR, nR,
                signalMass,
                outputDirectory, plotSuffix);

    delete fitResult;

    std::cout << spec.histName
              << " yield=" << result.yield
              << " mean=" << result.x0
              << " sigmaL=" << result.sigmaL
              << " sigmaR=" << result.sigmaR
              << " status=" << result.status << std::endl;

    return result;
}

double halfDiff(const std::map<std::string, FitParams> &params,
                const char *upName,
                const char *downName,
                double FitParams::*member)
{
    return (params.at(upName).*member - params.at(downName).*member) / 2.0;
}

RooFormulaVar makeSystParam(const char *name,
                            const char *title,
                            double nominal,
                            double deltaJES,
                            double deltaJER,
                            double deltaPES,
                            RooRealVar &thetaJES,
                            RooRealVar &thetaJER,
                            RooRealVar &thetaPES)
{
    const std::string formula = Form("%.17g + %.17g*@0 + %.17g*@1 + %.17g*@2",
                                     nominal, deltaJES, deltaJER, deltaPES);
    return RooFormulaVar(name, title, formula.c_str(),
                         RooArgList(thetaJES, thetaJER, thetaPES));
}

RooFormulaVar makePositiveSystParam(
    const char *name,
    const char *title,
    const std::map<std::string, FitParams> &params,
    double FitParams::*member,
    RooRealVar &thetaJES,
    RooRealVar &thetaJER,
    RooRealVar &thetaPES)
{
    const double nominal = params.at("sig").*member;
    const double jesUp = params.at("sig_JESUp").*member;
    const double jesDown = params.at("sig_JESDown").*member;
    const double jerUp = params.at("sig_JERUp").*member;
    const double jerDown = params.at("sig_JERDown").*member;
    const double pesUp = params.at("sig_PESUp").*member;
    const double pesDown = params.at("sig_PESDown").*member;

    // Interpolate each nuisance exponentially and use its fitted Up/Down
    // value on the corresponding side of zero.  This reproduces every
    // template at theta=+/-1 while keeping the parameter strictly positive
    // for all nuisance values seen by the likelihood minimizer.
    const std::string formula = Form(
        "%.17g*exp((@0>=0 ? %.17g*@0 : %.17g*@0)"
        "+(@1>=0 ? %.17g*@1 : %.17g*@1)"
        "+(@2>=0 ? %.17g*@2 : %.17g*@2))",
        nominal,
        std::log(jesUp / nominal), -std::log(jesDown / nominal),
        std::log(jerUp / nominal), -std::log(jerDown / nominal),
        std::log(pesUp / nominal), -std::log(pesDown / nominal));
    return RooFormulaVar(name, title, formula.c_str(),
                         RooArgList(thetaJES, thetaJER, thetaPES));
}

} // namespace

void produce_signal_DSCB_workspace_paramSyst(
    const char *inputName = "CstarToGJ.root",
    const char *outputName = "signal_DSCB_workspace_paramSyst.root",
    double xMin = 500.0,
    double xMax = 1400.0,
    double xminFit = 500.0,
    double xmaxFit = 1400.0,
    int signalMass = 1000)
{
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    gStyle->SetLineWidth(2);
    gStyle->SetFrameLineWidth(3);
    gStyle->SetTitleSize(0.048, "XY");
    gStyle->SetLabelSize(0.042, "XY");
    gStyle->SetPadTickX(1);
    gStyle->SetPadTickY(1);

    const TString outputDirectory = gSystem->DirName(outputName);
    gSystem->mkdir(outputDirectory, true);

    // Prefer the input sample path; also support relative paths within a sample.
    const std::string samplePath = std::string(inputName) + "/" + outputName +
                                   "/" + gSystem->WorkingDirectory();
    std::smatch hypothesisMatch;
    const std::regex hypothesisPattern("CstarToGJ_(M[0-9]+_f[0-9]+p[0-9]+)_");
    const TString plotSuffix = std::regex_search(samplePath, hypothesisMatch, hypothesisPattern)
        ? TString(("_" + hypothesisMatch[1].str()).c_str()) : TString("");

    if (xMin >= xMax || xminFit >= xmaxFit || xminFit < xMin || xmaxFit > xMax ||
        signalMass <= xminFit || signalMass >= xmaxFit) {
        std::cerr << "ERROR: invalid observable or fit range" << std::endl;
        return;
    }

    TFile inputFile(inputName, "READ");
    if (inputFile.IsZombie()) {
        std::cerr << "ERROR: cannot open " << inputName << std::endl;
        return;
    }

    RooRealVar x("x", "M_{#gamma+jet} [GeV]", xMin, xMax);
    x.setRange("fitRange", xminFit, xmaxFit);

    const std::vector<TemplateSpec> templates = {
        {"sig", "Nominal"},
        {"sig_JESUp", "JESUp"},
        {"sig_JESDown", "JESDown"},
        {"sig_JERUp", "JERUp"},
        {"sig_JERDown", "JERDown"},
        {"sig_PESUp", "PESUp"},
        {"sig_PESDown", "PESDown"}
    };

    std::map<std::string, FitParams> params;
    bool allOk = true;
    for (const TemplateSpec &spec : templates) {
        FitParams fit = fitTemplate(
            inputFile, x, spec, xminFit, xmaxFit, signalMass, outputDirectory, plotSuffix);
        params[spec.histName] = fit;
        allOk = allOk && (fit.status == 0) && (fit.yield > 0.0);
    }

    for (const TemplateSpec &spec : templates) {
        if (params.at(spec.histName).yield <= 0.0) {
            std::cerr << "ERROR: cannot build workspace because fit failed for "
                      << spec.histName << std::endl;
            return;
        }
    }

    const FitParams &nom = params.at("sig");

    const double dx0JES = halfDiff(params, "sig_JESUp", "sig_JESDown", &FitParams::x0);
    const double dsigmaLJES = halfDiff(params, "sig_JESUp", "sig_JESDown", &FitParams::sigmaL);
    const double dsigmaRJES = halfDiff(params, "sig_JESUp", "sig_JESDown", &FitParams::sigmaR);
    const double dalphaLJES = halfDiff(params, "sig_JESUp", "sig_JESDown", &FitParams::alphaL);
    const double dnLJES = halfDiff(params, "sig_JESUp", "sig_JESDown", &FitParams::nL);
    const double dalphaRJES = halfDiff(params, "sig_JESUp", "sig_JESDown", &FitParams::alphaR);
    const double dnRJES = halfDiff(params, "sig_JESUp", "sig_JESDown", &FitParams::nR);

    const double dx0JER = halfDiff(params, "sig_JERUp", "sig_JERDown", &FitParams::x0);
    const double dsigmaLJER = halfDiff(params, "sig_JERUp", "sig_JERDown", &FitParams::sigmaL);
    const double dsigmaRJER = halfDiff(params, "sig_JERUp", "sig_JERDown", &FitParams::sigmaR);
    const double dalphaLJER = halfDiff(params, "sig_JERUp", "sig_JERDown", &FitParams::alphaL);
    const double dnLJER = halfDiff(params, "sig_JERUp", "sig_JERDown", &FitParams::nL);
    const double dalphaRJER = halfDiff(params, "sig_JERUp", "sig_JERDown", &FitParams::alphaR);
    const double dnRJER = halfDiff(params, "sig_JERUp", "sig_JERDown", &FitParams::nR);

    const double dx0PES = halfDiff(params, "sig_PESUp", "sig_PESDown", &FitParams::x0);
    const double dsigmaLPES = halfDiff(params, "sig_PESUp", "sig_PESDown", &FitParams::sigmaL);
    const double dsigmaRPES = halfDiff(params, "sig_PESUp", "sig_PESDown", &FitParams::sigmaR);
    const double dalphaLPES = halfDiff(params, "sig_PESUp", "sig_PESDown", &FitParams::alphaL);
    const double dnLPES = halfDiff(params, "sig_PESUp", "sig_PESDown", &FitParams::nL);
    const double dalphaRPES = halfDiff(params, "sig_PESUp", "sig_PESDown", &FitParams::alphaR);
    const double dnRPES = halfDiff(params, "sig_PESUp", "sig_PESDown", &FitParams::nR);

    RooRealVar thetaJES("theta_JES", "theta_JES", 0.0, -5.0, 5.0);
    RooRealVar thetaJER("theta_JER", "theta_JER", 0.0, -5.0, 5.0);
    RooRealVar thetaPES("theta_PES", "theta_PES", 0.0, -5.0, 5.0);

    RooFormulaVar x0Syst = makeSystParam("x0_syst", "x0_syst",
                                         nom.x0, dx0JES, dx0JER, dx0PES,
                                         thetaJES, thetaJER, thetaPES);
    RooFormulaVar sigmaLSyst = makePositiveSystParam(
        "sigmaL_syst", "sigmaL_syst", params, &FitParams::sigmaL,
        thetaJES, thetaJER, thetaPES);
    RooFormulaVar sigmaRSyst = makePositiveSystParam(
        "sigmaR_syst", "sigmaR_syst", params, &FitParams::sigmaR,
        thetaJES, thetaJER, thetaPES);
    RooFormulaVar alphaLSyst = makePositiveSystParam(
        "alphaL_syst", "alphaL_syst", params, &FitParams::alphaL,
        thetaJES, thetaJER, thetaPES);
    RooFormulaVar nLSyst = makePositiveSystParam(
        "nL_syst", "nL_syst", params, &FitParams::nL,
        thetaJES, thetaJER, thetaPES);
    RooFormulaVar alphaRSyst = makePositiveSystParam(
        "alphaR_syst", "alphaR_syst", params, &FitParams::alphaR,
        thetaJES, thetaJER, thetaPES);
    RooFormulaVar nRSyst = makePositiveSystParam(
        "nR_syst", "nR_syst", params, &FitParams::nR,
        thetaJES, thetaJER, thetaPES);

    RooCrystalBall dscb("dscb", "DSCB with shape systematics",
                        x, x0Syst, sigmaLSyst, sigmaRSyst,
                        alphaLSyst, nLSyst, alphaRSyst, nRSyst);

    RooRealVar nsig("nsig", "signal yield", nom.yield, 0.0, 10.0 * nom.yield);

    RooWorkspace ws("ws", "workspace");
    ws.import(dscb);
    ws.import(nsig);
    ws.writeToFile(outputName);

    std::cout << "\nNominal parameters and symmetric diagnostic deltas:\n";
    std::cout << "Positive parameters use piecewise exponential Up/Down interpolation.\n";
    std::cout << "parameter nominal delta_JES delta_JER delta_PES\n";
    std::cout << "x0 " << nom.x0 << " " << dx0JES << " " << dx0JER << " " << dx0PES << "\n";
    std::cout << "sigmaL " << nom.sigmaL << " " << dsigmaLJES << " " << dsigmaLJER << " " << dsigmaLPES << "\n";
    std::cout << "sigmaR " << nom.sigmaR << " " << dsigmaRJES << " " << dsigmaRJER << " " << dsigmaRPES << "\n";
    std::cout << "alphaL " << nom.alphaL << " " << dalphaLJES << " " << dalphaLJER << " " << dalphaLPES << "\n";
    std::cout << "nL " << nom.nL << " " << dnLJES << " " << dnLJER << " " << dnLPES << "\n";
    std::cout << "alphaR " << nom.alphaR << " " << dalphaRJES << " " << dalphaRJER << " " << dalphaRPES << "\n";
    std::cout << "nR " << nom.nR << " " << dnRJES << " " << dnRJER << " " << dnRPES << "\n";

    std::cout << "\nWorkspace contents:\n";
    ws.Print();
    std::cout << "\nWrote " << outputName << std::endl;

    if (!allOk) {
        std::cerr << "WARNING: at least one fit returned non-zero status."
                  << std::endl;
    }
}
