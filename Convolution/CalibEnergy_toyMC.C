/*************************************************************************
    > File Name: CalibEnergy.C
    > Author: Jingbo Wang
    > Mail: jiowang@ucdavis.edu 
    > Created Time: Tue Oct 22 15:28:35 2019
 ************************************************************************/
#include "ArtieStyle.C"
//#include "ArtieTree.h"
//#include "ArtieTree.C"
#include <TH2.h>
#include <TH1.h>
#include <TCanvas.h> 

void CalibEnergy_toyMC() {
	// Set plot style
	SetArtieStyle();  
	
	gStyle->SetOptFit(1111);
	
	//Get TOF errors
	TFile *ferror = new TFile("../../TOF_Corrections/Energy_Error_1Sigma.root");
	TGraph *toferrorplus = (TGraph*)ferror->Get("toferrorplus");
	TGraph *toferrorminus = (TGraph*)ferror->Get("toferrorminus");
	
	
	// function
  //TF1 *f1 = new TF1("f1", "1e6*pow(72.3*[0]/1000/(x+[1]), 2)", 0, 1000);
  
  //TF1* f1 =  new TF1("f1", "1.e6*(sqrt(1.0 / (1 - pow(([0] / (x+[1])) / 3e2, 2))) - 1.0)*939", 0, 1000); // e vs tof
  TF1* f1 =  new TF1("f1", "[0]/3e2/sqrt(1.-1./(1.+x/939e6)/(1.+x/939e6))+[1]", 0, 1000); // tof vs e
  f1->SetNpx(10000);
  f1->SetParName(0, "L_{eff}");
  f1->SetParName(1, "t_{d}");
  f1->SetParameter(0, 63.87);
  //f1->SetParLimits(1, -1, 1);
  f1->SetParameter(1, 0);
	

	
  TCanvas *c2 = new TCanvas("c2","c2", 0 , 0, 800, 600);
  
  // argon and Al resonance
  TF1* f2 =  new TF1("f2", "[0]/3e2/sqrt(1.-1./(1.+x/939e6)/(1.+x/939e6))+[1]", 0, 1000); // tof vs e
  f2->SetNpx(10000);
  f2->SetParName(0, "L_{eff}");
  f2->SetParName(1, "t_{d}");
  f2->SetParameter(0, f1->GetParameter(0));
  f2->SetParameter(1, 0.);
  
  
  double energy_ArAl[14] = {57e3, 160e3, 217.085e3, 250e3, 389e3, 0.035e6, 0.087e6, 0.120e6, 0.128e6, 0.145e6, 0.191e6, 0.205e6, 0.272e6, 0.2843e6}; // endf energy
  double energy_ArAl_error_plus[14] = {0};
  double energy_ArAl_error_minus[14] = {0};
  //double tof_ArAl[8] = {19.2836, 11.128, 9.51627, 8.83372, 23.7886, 14.9917, 12.8768, 11.4326}; // raw tof
  
  double tof_ArAl[14] = {19.586, 11.649, 9.940, 9.304, 7.457, 24.732,    15.647,    13.345,   12.950,   12.147,   10.629,   10.171,    8.937,    8.640}; // corrected tof assuming 64.1m
  //double toferror_Ar_Al[8] = {1.22647, 0.172354, 0.913465, 0.902365, 0.362603, 0.288447, 0.173506, 0.346215};
  //double enerror_Ar_Al[8] = {0};
  double toferror_ArAl_plus[14] = {0};
  double toferror_ArAl_minus[14] = {0};
  for(int i=0;i<14;i++) {
    toferror_ArAl_plus[i] = 	toferrorplus->Eval(tof_ArAl[i]*1000)/1000;
    toferror_ArAl_minus[i] = 	toferrorminus->Eval(tof_ArAl[i]*1000)/1000;
    cout<<"tof = "<<tof_ArAl[i]<<" +- "<<toferror_ArAl_plus[i]<<" "<<toferror_ArAl_minus[i] <<" us"<<endl;
  }
  
  //TGraphErrors *gr_Ar_Al = new TGraphErrors(8, tof_ArAl, energy_ArAl, toferror_ArAl, enerror_ArAl);
  TGraphAsymmErrors *gr_ArAl = new TGraphAsymmErrors(14,  energy_ArAl, tof_ArAl, energy_ArAl_error_minus, energy_ArAl_error_plus, toferror_ArAl_minus, toferror_ArAl_plus); // tof vs e
  
  double energy_Ar[5] = {57e3, 160e3, 217.085e3, 250e3, 389e3};
  double tof_Ar[5] = {19.605, 11.649, 9.946, 9.260, 7.474}; 
  TGraph *gr_Ar = new TGraph(5, energy_Ar, tof_Ar);
  
  double energy_Al[9] = {0.035e6, 0.087e6,    0.120e6,   0.128e6,  0.145e6, 0.191e6, 0.205e6, 0.272e6, 0.2843e6};
  double tof_Al[9] =    {24.745,    15.647,    13.345,   12.965,   12.147,   10.652,   10.183,    8.940,    8.640}; 
  TGraph *gr_Al = new TGraph(9, energy_Al, tof_Al);
  
  gr_ArAl->GetYaxis()->SetTitle("Corrected Time of Flight [us]");
  gr_ArAl->GetXaxis()->SetTitle("ENDF Energy [eV]");
  gr_ArAl->SetTitle("");
  gr_ArAl->Draw("ap");
  gr_ArAl->SetMarkerStyle(0);
  f2->SetParameter(0, f1->GetParameter(0));
  f2->SetParameter(1, 0.3);
  gr_ArAl->Fit("f2"); 
  f2->SetLineColor(2);
  //f2->SetLineStyle(2);  
  f2->Draw("same");
  
  gr_Ar->SetMarkerColor(2);
  gr_Ar->SetMarkerStyle(25);
  gr_Ar->SetMarkerSize(2);
  gr_Al->SetMarkerStyle(26);
  gr_Al->SetMarkerColor(4);
  gr_Al->SetMarkerSize(2);
                          
  gr_Ar->Draw("psame");   
  gr_Al->Draw("psame");   
  
  TLegend *legend = new TLegend(0.3,0.65,0.75,0.85);
  legend->AddEntry(gr_Ar,"ENDF Ar resonance","p");
  legend->AddEntry(gr_Al,"ENDF Al resonance","p");
  legend->Draw("same");
  
  
}