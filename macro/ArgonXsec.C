/*************************************************************************
    > File Name: AnalyzeHisto.C
    > Author: Jingbo Wang
    > Mail: jiowang@ucdavis.edu 
    > Created Time: Tue Nov  5 16:57:30 2019
 ************************************************************************/
 
#include "ArtieStyle.C"
#include "Parameters.C"

#include <iostream>
#include <vector>

void PlotArgon(TFile* f);
void XsecArgon(TFile* f);

//------------------------------------------------------------------------------
// Main function
void ArgonXsec() {
	// set styles
	SetArtieStyle();
	// copy root file
	//gSystem->Exec("rm output/ArgonXsec.root");
	gSystem->Exec("cp output/ArgonObject.root output/ArgonXsec.root");
	// open root File
	TFile* f = new TFile("output/ArgonXsec.root", "update");
	// Calculate argon cross-section
	XsecArgon(f);
	// Make argon plots
	PlotArgon(f);
	// Close file
	//f->Close();
}

void XsecArgon(TFile* f) {
  
  // get effective density of argon
  double n_LAr = Parameters::GetColumnDensity("Argon");
  
  // total beam charge
  int qbeamtot_lar = ((TH1I*)f->Get("lar_hQbeamTot"))->GetBinContent(1);
  int qbeamtot_gar = ((TH1I*)f->Get("lar_hQbeamTot"))->GetBinContent(1);
  
  // find TOF histograms from file
  TH1D *tof_lar = (TH1D*)f->Get("lar_tof_linearbin");
  TH1D *tof_gar = (TH1D*)f->Get("gar_tof_linearbin");
  
  // tranmission vs tof (lAr vs gAr, tof linear bin)
	TH1D* hTrans_vs_tof = (TH1D*)tof_lar->Clone();
	hTrans_vs_tof->Reset();
	hTrans_vs_tof->SetNameTitle("Trans_vs_tof","Transmission");
	hTrans_vs_tof->SetXTitle("TOF [ns]");
	hTrans_vs_tof->SetYTitle("Transmission Coefficient");
	
	// argon cross-section vs tof (lAr vs gAr, energy log bin)
	TH1D* hXsec_vs_tof= (TH1D*)tof_lar->Clone();
	hXsec_vs_tof->Reset();
	hXsec_vs_tof->SetNameTitle("xsec_vs_tof","Cross-section");
	hXsec_vs_tof->SetXTitle("TOF [ns]");
	hXsec_vs_tof->SetYTitle("Cross-section [barn]");
  
  // loop over TOF bins
  for(int i=1; i<=hXsec_vs_tof->GetNbinsX(); i++) {
    double transCoeff = 1.;
    if(tof_gar->GetBinContent(i)>0.) {
    	transCoeff = tof_lar->GetBinContent(i)/tof_gar->GetBinContent(i)*(qbeamtot_gar*1.0/qbeamtot_lar);
      hTrans_vs_tof->SetBinContent(i, transCoeff);
    }
    double xs = 999.;
    if(transCoeff>0.) xs=log(transCoeff)/(-1.*n_LAr);
    hXsec_vs_tof->SetBinContent(i,xs);
  }
  f->cd(); hTrans_vs_tof->Write();
  
  // find energy histograms from file
  TH1D *eneLinearBin_lar = (TH1D*)f->Get("lar_energy_linearbin");
  TH1D *eneLinearBin_gar = (TH1D*)f->Get("gar_energy_linearbin");
  
  // tranmission vs energy (lAr vs gAr, energy linear bin)
	TH1D* hTrans_vs_e_linearbin = (TH1D*)eneLinearBin_lar->Clone();
	hTrans_vs_e_linearbin->Reset();
	hTrans_vs_e_linearbin->SetNameTitle("Trans_vs_e_linearbin","Transmission(linear bin)");
	hTrans_vs_e_linearbin->SetXTitle("Energy [eV]");
	hTrans_vs_e_linearbin->SetYTitle("Transmission");
	f->cd(); hTrans_vs_e_linearbin->Write();
	
	// argon cross-section vs energy lAr vs gAr, energy linear bin	
	
	TH1D* hXsec_vs_e_linearbin = (TH1D*)eneLinearBin_lar->Clone();
	hXsec_vs_e_linearbin->Reset();
	hXsec_vs_e_linearbin->SetNameTitle("xsec_vs_e_linearbin","Cross-section (linear bin)");
	hXsec_vs_e_linearbin->SetXTitle("Energy [eV]");
	hXsec_vs_e_linearbin->SetYTitle("Cross-section [barn]");
  
  // loop over energy bins
  for(int i=0; i<hXsec_vs_e_linearbin->GetNbinsX(); i++) {
  	double transCoeff = 1.;
  	double xsec = 999.;
  	int larCount = eneLinearBin_lar->GetBinContent(i+1);
    int garCount = eneLinearBin_gar->GetBinContent(i+1);   
    double larError = TMath::Sqrt(larCount)/larCount;
    double garError = TMath::Sqrt(garCount)/garCount;
    double transCoeffError = sqrt(pow(larError, 2) + pow(garError, 2)); 
    double xsecError = (1./n_LAr)*transCoeffError;       
    if(garCount>0.) {
    	transCoeff = larCount*1.0/garCount*(qbeamtot_gar*1.0/qbeamtot_lar);
      hTrans_vs_e_linearbin->SetBinContent(i+1, transCoeff);
      hTrans_vs_e_linearbin->SetBinError(i+1, transCoeffError);
    }
    if(transCoeff>0.) xsec=log(transCoeff)/(-1.*n_LAr); 
    hXsec_vs_e_linearbin->SetBinContent(i+1, xsec);
    hXsec_vs_e_linearbin->SetBinError(i+1, xsecError);
  }
  f->cd(); 
  hTrans_vs_e_linearbin->Write();
  hXsec_vs_e_linearbin->Write();
  
  // find energy histograms from file
  TH1D *eneLogBin_lar = (TH1D*)f->Get("lar_energy_logbin");
  TH1D *eneLogBin_gar = (TH1D*)f->Get("gar_energy_logbin");
  
  // tranmission vs energy (lAr vs gAr, energy log bin)
	TH1D* hTrans_vs_e_logbin = (TH1D*)eneLogBin_lar->Clone();
	hTrans_vs_e_logbin->Reset();
	hTrans_vs_e_logbin->SetNameTitle("Trans_vs_e_logbin","Transmission(log bin)");
	hTrans_vs_e_logbin->SetXTitle("Energy [eV]");
	hTrans_vs_e_logbin->SetYTitle("Transmission");
	f->cd(); hTrans_vs_e_logbin->Write();
	
	// argon cross-section vs energy lAr vs gAr, energy log bin	
	
	TH1D* hXsec_vs_e_logbin = (TH1D*)eneLogBin_lar->Clone();
	hXsec_vs_e_logbin->Reset();
	hXsec_vs_e_logbin->SetNameTitle("xsec_vs_e_logbin","Cross-section (log bin)");
	hXsec_vs_e_logbin->SetXTitle("Energy [eV]");
	hXsec_vs_e_logbin->SetYTitle("Cross-section [barn]");
  
  // loop over energy bins
  for(int i=0; i<hXsec_vs_e_logbin->GetNbinsX(); i++) {
  	double transCoeff = 1.;
  	double xsec = 999.;
  	int larCount = eneLogBin_lar->GetBinContent(i+1);
    int garCount = eneLogBin_gar->GetBinContent(i+1);   
    double larError = TMath::Sqrt(larCount)/larCount;
    double garError = TMath::Sqrt(garCount)/garCount;
    double transCoeffError = sqrt(pow(larError, 2) + pow(garError, 2)); 
    double xsecError = (1./n_LAr)*transCoeffError;       
    if(garCount>0.) {
    	transCoeff = larCount*1.0/garCount*(qbeamtot_gar*1.0/qbeamtot_lar);
      hTrans_vs_e_logbin->SetBinContent(i+1, transCoeff);
      hTrans_vs_e_logbin->SetBinError(i+1, transCoeffError);
    }
    if(transCoeff>0.) xsec=log(transCoeff)/(-1.*n_LAr); 
    hXsec_vs_e_logbin->SetBinContent(i+1, xsec);
    hXsec_vs_e_logbin->SetBinError(i+1, xsecError);
  }
  f->cd(); 
  hTrans_vs_e_logbin->Write();
  hXsec_vs_e_logbin->Write();

}

void PlotArgon(TFile* f) {
	
	TCanvas *c[20];
  TLegend *l[20];
  int ir= 0;
	
	// TOF
  TH1D* htof_lar = (TH1D*)f->Get("lar_tof_linearbin");
  TH1D* htof_gar = (TH1D*)f->Get("gar_tof_linearbin");
  
	ir++;
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
  c[ir]->cd();	   
  c[ir]->SetLogx();
	c[ir]->SetLogy();  
	htof_gar->SetTitle("Time-of-Flight");
	htof_gar->SetXTitle("Time-of-Flight [ns]");
  htof_gar->SetYTitle("Count [/10ns]");
  //htof_gar->GetYaxis()->SetRangeUser(0,henergy_gar->GetMaximum()*1.6);
  htof_gar->SetLineColor(4);
  htof_gar->SetMarkerStyle(20);
  htof_gar->SetMarkerColor(4);    
  //htof_gar->SetMinimum(0);
  htof_gar->Draw("PE");
  htof_lar->SetXTitle("Time-of-Flight [ns]");
  htof_lar->SetYTitle("Count [/10ns]");
  htof_lar->SetLineColor(2);
  htof_lar->SetMarkerStyle(20);
  htof_lar->SetMarkerColor(2);
  htof_lar->Draw("PEsame");
	l[ir] = new TLegend(0.55,0.7,0.85,0.85);
  l[ir]->AddEntry(htof_gar,"GAr-fill","l");
  l[ir]->AddEntry(htof_lar,"LAr-fill","l");
  l[ir]->Draw("same");
  f->cd(); c[ir]->Write();
  
  // Energy
  TH1D* henergy_lar = (TH1D*)f->Get("lar_energy_logbin");
  TH1D* henergy_gar = (TH1D*)f->Get("gar_energy_logbin");
  ir++;
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
  c[ir]->cd();	 
  //c[ir]->SetLogx();
	c[ir]->SetLogy();   
	henergy_gar->SetTitle("Energy from TOF (log bin)");      
  henergy_gar->SetXTitle("Energy [eV]");
  henergy_gar->SetYTitle("Count [/keV]");
  //henergy_gar->GetYaxis()->SetRangeUser(0,henergy_gar->GetMaximum()*1.6);
  henergy_gar->SetLineColor(4);
  henergy_gar->SetMarkerStyle(20);
  henergy_gar->SetMarkerColor(4);    
  //henergy_gar->SetMinimum(0);
  henergy_gar->Draw("PE");
  henergy_lar->SetXTitle("Energy [eV]");
  henergy_lar->SetYTitle("Count [/keV]");
  henergy_lar->SetLineColor(2);
  henergy_lar->SetMarkerStyle(20);
  henergy_lar->SetMarkerColor(2);
  henergy_lar->Draw("PEsame"); 
  l[ir] = new TLegend(0.55,0.7,0.85,0.85);
  l[ir]->AddEntry(henergy_gar,"GAr-fill","l");
  l[ir]->AddEntry(henergy_lar,"LAr-fill","l");
  l[ir]->Draw("same");
  f->cd(); c[ir]->Write();
  
  // Transmission vs tof, linear bin
	TH1D* hTrans_vs_tof = (TH1D*)f->Get("Trans_vs_tof");
	ir++;
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
  c[ir]->cd();
  hTrans_vs_tof->SetXTitle("Kinetic Energy (eV)");
  hTrans_vs_tof->SetYTitle("Transmission coefficient");
  hTrans_vs_tof->SetLineColor(4);
  hTrans_vs_tof->SetMarkerStyle(20);
  hTrans_vs_tof->SetMarkerColor(4);
  hTrans_vs_tof->Draw("hist");
  f->cd(); c[ir]->Write();
  
  // Transmission vs energy, linearbin
	TH1D* hTrans_vs_e_linearbin = (TH1D*)f->Get("Trans_vs_e_linearbin");
	ir++;
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
  c[ir]->cd();
  hTrans_vs_e_linearbin->SetXTitle("Kinetic Energy (eV)");
  hTrans_vs_e_linearbin->SetYTitle("Transmission coefficient");
  hTrans_vs_e_linearbin->SetLineColor(4);
  hTrans_vs_e_linearbin->SetMarkerStyle(20);
  hTrans_vs_e_linearbin->SetMarkerColor(4);
  hTrans_vs_e_linearbin->Draw("hist");
  f->cd(); c[ir]->Write();
  
	// Transmission vs energy, logbin
	TH1D* hTrans_vs_e_logbin = (TH1D*)f->Get("Trans_vs_e_logbin");
	ir++;
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
  c[ir]->cd();
  hTrans_vs_e_logbin->SetXTitle("Kinetic Energy (eV)");
  hTrans_vs_e_logbin->SetYTitle("Transmission coefficient");
  hTrans_vs_e_logbin->SetLineColor(4);
  hTrans_vs_e_logbin->SetMarkerStyle(20);
  hTrans_vs_e_logbin->SetMarkerColor(4);
  hTrans_vs_e_logbin->Draw("hist");
  f->cd(); c[ir]->Write();
  
  // ENDF natural argon
  TFile *fENDF = new TFile("xsec/xsec_tot_argon_nat.root");	
	TGraph *grENDF = (TGraph*)fENDF->Get("Ar-nat");
	grENDF->SetNameTitle("ENDF Ar-nat", "ENDF Ar-nat");  
  grENDF->SetLineColor(1);
  grENDF->SetLineWidth(2);  
  TGraph *grENDF_rescale = new TGraph();  
  int nPoints = grENDF->GetN(); // number of points 
  for(int i=0; i < nPoints; ++i) {
     double x,y;
     grENDF->GetPoint(i, x, y); //eV
     grENDF_rescale->SetPoint(i, x*1000, y); 
  }                        
  grENDF_rescale->GetXaxis()->SetTitle("Energy [eV]");
  grENDF_rescale->GetYaxis()->SetTitle("Cross-section [barn]");
  fENDF->Close();
  delete fENDF; fENDF = 0;
  
  // Winters' natural Argon
  double x = 0, y = 0, dx = 0, dy=0;
	int counter = 0;
  TGraphErrors *grWinters = new TGraphErrors();
  std::ifstream fWinters("xsec/Winters.txt", ios::in);
  while(!fWinters.eof() ) {
    fWinters>>x>>y>>dy;
    grWinters->SetPoint(counter, x*1e6, y);
    grWinters->SetPointError(counter, dx, dy);
    counter++;   
  }
  grWinters->SetNameTitle("Winters' data", "Winters' data");  
  grWinters->SetLineColor(2);
  grWinters->SetMarkerColor(2);
  grWinters->SetLineWidth(2);
  
  // Cross-section vs energy, linearbin
  ir++;
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
  c[ir]->cd();
  c[ir]->SetLogy();  
  
	TH1D* hxsec_vs_e_linearbin = (TH1D*)f->Get("xsec_vs_e_linearbin");	
  hxsec_vs_e_linearbin->SetXTitle("Kinetic Energy (eV)");
  hxsec_vs_e_linearbin->SetYTitle("#sigma_{tot} (b)");
  hxsec_vs_e_linearbin->SetLineColor(4);
  hxsec_vs_e_linearbin->SetMarkerStyle(20);
  hxsec_vs_e_linearbin->SetMarkerColor(4);
  grENDF_rescale->SetTitle("Cross-section (linearbin)");
  grENDF_rescale->DrawClone("al");
  grWinters->Draw("Psame");
  hxsec_vs_e_linearbin->Draw("PEsame");
  l[ir] = new TLegend(0.3,0.7,0.65,0.85);
  l[ir]->AddEntry(grENDF,"ENDF Ar-nat","l");
  l[ir]->AddEntry(grWinters,"Winters","l");
  l[ir]->AddEntry(hxsec_vs_e_linearbin,"LAr (linear bin)","l");
  l[ir]->Draw("same");
  f->cd(); c[ir]->Write();  
  
  
	// Cross-section vs energy, logbin
	ir++;
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
  c[ir]->cd();
  c[ir]->SetLogy();  
	TH1D* hxsec_vs_e_log = (TH1D*)f->Get("xsec_vs_e_logbin");	
  hxsec_vs_e_log->SetXTitle("Kinetic Energy (eV)");
  hxsec_vs_e_log->SetYTitle("#sigma_{tot} (b)");
  hxsec_vs_e_log->SetLineColor(4);
  hxsec_vs_e_log->SetMarkerStyle(20);
  hxsec_vs_e_log->SetMarkerColor(4);
  grENDF_rescale->SetTitle("Total Cross-section (logbin)");
  grENDF_rescale->DrawClone("al");
  grWinters->Draw("Psame");
  hxsec_vs_e_log->Draw("PEsame");
  l[ir] = new TLegend(0.3,0.7,0.65,0.85);
  l[ir]->AddEntry(grENDF,"ENDF Ar-nat","l");
  l[ir]->AddEntry(grWinters,"Winters","l");
  l[ir]->AddEntry(hxsec_vs_e_log,"LAr (log bin)","l");
  l[ir]->Draw("same");
  
  f->cd(); c[ir]->Write();
  //f->Close();
  
  
  
}