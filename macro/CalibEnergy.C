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

void CalibEnergy1();
void CalibEnergy2();

void CalibEnergy() {
	//CalibEnergy1();
  CalibEnergy2();
}

void CalibEnergy1() {
	// Set plot style
	SetArtieStyle();  
	
	gStyle->SetOptFit(1111);
	
	//Get TOF errors
	TFile *ferror = new TFile("../TOF_Corrections/Energy_Error_1Sigma.root");
	TGraph *toferrorplus = (TGraph*)ferror->Get("toferrorplus");
	TGraph *toferrorminus = (TGraph*)ferror->Get("toferrorminus");
	
	
	// function
  //TF1 *f1 = new TF1("f1", "1e6*pow(72.3*[0]/1000/(x+[1]), 2)", 0, 1000);
  
  //TF1* f1 =  new TF1("f1", "1.e6*(sqrt(1.0 / (1 - pow(([0] / (x+[1])) / 3e2, 2))) - 1.0)*939", 0, 1000); // e vs tof
  TF1* f1 =  new TF1("f1", "[0]/3e2/sqrt(1.-1./(1.+x/939e6)/(1.+x/939e6))+[1]", 0, 1000); // tof vs e
  f1->SetNpx(10000);
  f1->SetParName(0, "L");
  f1->SetParName(1, "#DeltaT");
  f1->SetParameter(0, 65);
  //f1->SetParLimits(1, -1, 1);
  f1->SetParameter(1, 0);
	
	TCanvas *c1 = new TCanvas("c1","c1", 0 , 0, 800, 600);
	double energy_Cd[6] = {27, 67, 85.4, 89.7, 164.4, 192.4};
	//double energy_Cd[6] = {27, 65.56, 83.1, 87.6, 161.4, 189.1}; // dummy
  //double tof_Cd[6] = {877.964, 563.922, 500.117, 487.010, 359.487, 331.757}; // raw tof
  double energy_Cd_error_plus[6] = {0};
  double energy_Cd_error_minus[6] = {0};
  double tof_Cd[6] = {876.453, 562.876, 499.246, 486.119, 358.503, 331.011}; // corrected tof assuming 64.1 m
  //double toferror_Cd[6] = {1.41421e-3, 8.01221e-2, 6.95158e-2, 3.19011e-2, 6.98472e-2, 8.60484e-2};
  //double toferror_Cd[6] = {14.1421, 28.01221, 26.95158, 13.19011, 26.98472, 18.60484}; // dummy
  double toferror_Cd_plus[6] = {0};
  double toferror_Cd_minus[6] = {0};
  for(int i=0;i<6;i++) {
    toferror_Cd_plus[i] = 	toferrorplus->Eval(tof_Cd[i]*1000)/1000;
    toferror_Cd_minus[i] = 	toferrorminus->Eval(tof_Cd[i]*1000)/1000;
    cout<<"tof = "<<tof_Cd[i]<<" +- "<<toferror_Cd_plus[i]<<" "<<toferror_Cd_minus[i] <<" us"<<endl;
  }

  
  TGraphAsymmErrors *gr_Cd = new TGraphAsymmErrors(6,  energy_Cd, tof_Cd, energy_Cd_error_minus, energy_Cd_error_plus, toferror_Cd_minus, toferror_Cd_plus); // tof vs e
  //TGraphAsymmErrors *gr_Cd = new TGraphAsymmErrors(6,  tof_Cd, energy_Cd, toferror_Cd_minus, toferror_Cd_plus, energy_error_minus, energy_error_plus); // e vs tof
  
  //double toferror_Cd[6] = {0};
  //double enerror_Cd[6] = {0};
  //TGraphErrors *gr_Cd = new TGraphErrors(6,  energy_Cd, tof_Cd,enerror_Cd, toferror_Cd);
	//TGraphErrors *gr_Cd = new TGraphErrors(6, tof_Cd, energy_Cd, toferror_Cd, enerror_Cd);
  gr_Cd->SetMarkerStyle(4);
  gr_Cd->GetYaxis()->SetTitle("Corrected Time of Flight [us]");
  gr_Cd->GetXaxis()->SetTitle("ENDF Energy [eV]");
  gr_Cd->Draw("ap");
  
  gr_Cd->Fit("f1","V");
//  gr_Cd->Fit("f1", "WQRN"); 
//  gr_Cd->Fit("f1", "RM+"); 
  
  f1->SetLineColor(2);
  //f1->Draw("same");
  TLegend *legend2 = new TLegend(0.3,0.65,0.85,0.85);
  legend2->AddEntry(gr_Cd,"ENDF Cd resonance","p");
  //legend2->AddEntry(f1,Form("L_{fit}=%f m, #DeltaT_{fit}=%f #mus", f1->GetParameter(0), f1->GetParameter(1)),"l");
  legend2->Draw("same");
	
  TCanvas *c2 = new TCanvas("c2","c2", 0 , 0, 800, 600);
  
  // argon and Al resonance
  TF1* f2 =  new TF1("f2", "[0]/3e2/sqrt(1.-1./(1.+x/939e6)/(1.+x/939e6))+[1]", 0, 1000); // tof vs e
  f2->SetNpx(10000);
  f2->SetParName(0, "L");
  f2->SetParName(1, "#DeltaT");
  f2->SetParameter(0, f1->GetParameter(0));
  f2->SetParameter(1, 0.);
  
  
  double energy_ArAl[8] = {57e3, 160e3, 217.085e3, 250e3, 0.035e6, 0.087e6, 0.128e6, 0.145e6}; // endf energy
  double energy_ArAl_error_plus[8] = {0};
  double energy_ArAl_error_minus[8] = {0};
  //double tof_ArAl[8] = {19.2836, 11.128, 9.51627, 8.83372, 23.7886, 14.9917, 12.8768, 11.4326}; // raw tof
  
  double tof_ArAl[8] = {19.1220, 11.1512, 9.50272, 8.83008, 23.5486, 14.9917, 12.85, 11.6}; // corrected tof assuming 64.1m
  //double toferror_Ar_Al[8] = {1.22647, 0.172354, 0.913465, 0.902365, 0.362603, 0.288447, 0.173506, 0.346215};
  //double enerror_Ar_Al[8] = {0};
  double toferror_ArAl_plus[8] = {0};
  double toferror_ArAl_minus[8] = {0};
  for(int i=0;i<8;i++) {
    toferror_ArAl_plus[i] = 	toferrorplus->Eval(tof_ArAl[i]*1000)/1000;
    toferror_ArAl_minus[i] = 	toferrorminus->Eval(tof_ArAl[i]*1000)/1000;
    cout<<"tof = "<<tof_ArAl[i]<<" +- "<<toferror_ArAl_plus[i]<<" "<<toferror_ArAl_minus[i] <<" us"<<endl;
  }
  
  //TGraphErrors *gr_Ar_Al = new TGraphErrors(8, tof_ArAl, energy_ArAl, toferror_ArAl, enerror_ArAl);
  TGraphAsymmErrors *gr_ArAl = new TGraphAsymmErrors(6,  energy_ArAl, tof_ArAl, energy_ArAl_error_minus, energy_ArAl_error_plus, toferror_ArAl_minus, toferror_ArAl_plus); // tof vs e
  
  double energy_Ar[4] = {57e3, 160e3, 217.085e3, 250e3};
  double tof_Ar[4] = {19.1220, 11.1512, 9.50272, 8.83008}; 
  TGraph *gr_Ar = new TGraph(4, energy_Ar, tof_Ar);
//  gr_Ar->SetPoint(0, 19.2836, 57e3); // 57 keV
//  gr_Ar->SetPoint(1,  11.128, 160e3); // 160 keV
//  gr_Ar->SetPoint(2, 9.51627, 217.085e3); // 220 keV
//  gr_Ar->SetPoint(3, 8.83372, 250e3); // 250 keV 
  
  double energy_Al[4] = {0.035e6, 0.087e6, 0.128e6, 0.145e6};
  double tof_Al[4] = {23.5486, 14.9917, 12.85, 11.6}; 
  TGraph *gr_Al = new TGraph(4, energy_Al, tof_Al);
//  gr_Al->SetPoint(4, 23.7886, 0.035e6); // 0.35 MeV
//  gr_Al->SetPoint(5, 14.9917, 0.087e6);
//  gr_Al->SetPoint(6, 12.8768, 0.128e6);
//  gr_Al->SetPoint(7, 11.4326, 0.145e6); 
  
  gr_ArAl->GetYaxis()->SetTitle("Corrected Time of Flight [us]");
  gr_ArAl->GetXaxis()->SetTitle("ENDF Energy [eV]");
  gr_ArAl->SetTitle("");
  gr_ArAl->Draw("ap");
  gr_ArAl->SetMarkerStyle(0);
  f2->SetParameter(0, 65);
  f2->SetParameter(1, 0.3);
  gr_ArAl->Fit("f2"); 
  f2->SetLineColor(2);
  //f2->SetLineStyle(2);  
  f2->Draw("same");
                       
  gr_Ar->SetMarkerStyle(4);  
  gr_Al->SetMarkerStyle(25);    
  gr_Ar->Draw("psame");   
  gr_Al->Draw("psame");   
  
  TLegend *legend = new TLegend(0.3,0.65,0.75,0.85);
  legend->AddEntry(gr_Ar,"ENDF Ar resonance","p");
  legend->AddEntry(gr_Al,"ENDF Al resonance","p");
  //legend->AddEntry(f,"E = (72.3*L/t)^{2}, L_{fit}=62.1 m","l");
  //legend->AddEntry(f1,"E = (72.3*0.0651/(t+#DeltaT)^{2}, #DeltaT_{fit}=0.5 #mus","l");
  //legend->AddEntry(f2,Form("L_{fit}=%f m ", f2->GetParameter(0)),"");
  //legend->AddEntry(f2,Form("#DeltaT_{fit}=%f #mus", f2->GetParameter(1)),"");
  legend->Draw("same");
  
  // All resonances
  //TF1* f3 =  new TF1("f3", "1e6*(sqrt(1.0 / (1 - pow(([0] / (x+[1])) / 3e2, 2))) - 1.0)*939", 0, 1000); 
  TF1* f3 =  new TF1("f3", "[0]/3e2/sqrt(1.-1./(1.+x/939e6)/(1.+x/939e6))+[1]", 0, 1000); // tof vs e
  f3->SetNpx(10000);
  f3->SetParName(0, "L");
  f3->SetParName(1, "#DeltaT");
  f3->SetParameter(0, f1->GetParameter(0));
  f3->SetParameter(1, f2->GetParameter(1));
  
  double energy[14] = {57e3, 160e3, 217.085e3, 250e3, 0.035e6, 0.087e6, 0.128e6, 0.145e6, 27, 67, 85.4, 89.7, 164.4, 192.4};
  //double tof[14] = {19.2836, 11.128, 9.51627, 8.83372, 23.7886, 14.9917, 12.8768, 11.4326, 876.549, 562.846, 499.246, 486.112, 358.753, 331.081}; //raw
  double tof[14] = {19.2836, 11.128, 9.51627, 8.83372, 23.7886, 14.9917, 12.8768, 11.4326, 876.453, 562.876, 499.246, 486.119, 358.503, 331.011}; //corrected
  //double toferror[14] = {1.22647, 0.172354, 0.913465, 0.902365, 0.362603, 0.288447, 0.173506, 0.346215, 1.41421e-3, 8.01221e-2, 6.95158e-2, 3.19011e-2, 6.98472e-2, 8.60484e-2};
  //double enerror[14] = {0};
  
  double energy_error_plus[14] = {0};
  double energy_error_minus[14] = {0};
  
  double toferror_plus[14] = {0};
  double toferror_minus[14] = {0};
  for(int i=0;i<14;i++) {
    toferror_plus[i] = 	toferrorplus->Eval(tof[i]*1000)/1000;
    toferror_minus[i] = 	toferrorminus->Eval(tof[i]*1000)/1000;
    //cout<<"tof = "<<tof_ArAl[i]<<" +- "<<toferror_plus[i]<<" "<<toferror_minus[i] <<" us"<<endl;
  }
  
  //TGraphErrors *gr = new TGraphErrors(14, tof, energy, toferror, enerror);
  TGraphAsymmErrors *gr = new TGraphAsymmErrors(14,  energy, tof, energy_error_minus, energy_error_plus, toferror_minus, toferror_plus); // tof vs e
  
  TCanvas *c3 = new TCanvas("c3","c3", 0 , 0, 800, 600);
  c3->SetLogx();
  c3->SetLogy();
  gr->SetTitle("");
  gr->Draw("ap");
  gr->Fit("f3"); 
  f3->Draw("same");
  gr->GetYaxis()->SetTitle("Corrected Time of Flight [us]");
  gr->GetXaxis()->SetTitle("ENDF Energy [eV]");
  gr->GetYaxis()->SetRangeUser(1, 1e4);
  gr->GetXaxis()->SetRangeUser(10, 1e6);
  
}

void CalibEnergy2() {
	// Set plot style
	SetArtieStyle();  
	
	gStyle->SetOptFit(1111);
	
	//Get TOF errors
	TFile *ferror = new TFile("../TOF_Corrections/Energy_Error_1Sigma.root");
	TGraph *toferrorplus = (TGraph*)ferror->Get("toferrorplus");
	TGraph *toferrorminus = (TGraph*)ferror->Get("toferrorminus");
	
	
	// function
  //TF1 *f1 = new TF1("f1", "1e6*pow(72.3*[0]/1000/(x+[1]), 2)", 0, 1000);
  
  //TF1* f1 =  new TF1("f1", "1.e6*(sqrt(1.0 / (1 - pow(([0] / (x+[1])) / 3e2, 2))) - 1.0)*939", 0, 1000); // e vs tof
  TF1* f1 =  new TF1("f1", "[0]/3e2/sqrt(1.-1./(1.+x/939e6)/(1.+x/939e6))+[1]", 0, 1000); // tof vs e
  f1->SetNpx(10000);
  f1->SetParName(0, "L");
  f1->SetParName(1, "#DeltaT");
  f1->SetParameter(0, 64);
  //f1->SetParLimits(1, -1, 1);
  f1->SetParameter(1, 0);
	
	TCanvas *c1 = new TCanvas("c1","c1", 0 , 0, 800, 600);
	double energy_Cd[6] = {27, 67, 85.4, 89.7, 164.4, 192.4};
	//double energy_Cd[6] = {27, 65.56, 83.1, 87.6, 161.4, 189.1}; // dummy
  //double tof_Cd[6] = {877.964, 563.922, 500.117, 487.010, 359.487, 331.757}; // raw tof
  double energy_Cd_error_plus[6] = {0};
  double energy_Cd_error_minus[6] = {0};
  double tof_Cd[6] = {875.868, 562.697, 498.850, 486.092, 358.498, 330.888}; // corrected tof assuming 64.1 m
  //double toferror_Cd[6] = {1.41421e-3, 8.01221e-2, 6.95158e-2, 3.19011e-2, 6.98472e-2, 8.60484e-2};
  //double toferror_Cd[6] = {14.1421, 28.01221, 26.95158, 13.19011, 26.98472, 18.60484}; // dummy
  double toferror_Cd_plus[6] = {0};
  double toferror_Cd_minus[6] = {0};
  for(int i=0;i<6;i++) {
    toferror_Cd_plus[i] = 	toferrorplus->Eval(tof_Cd[i]*1000)/1000;
    toferror_Cd_minus[i] = 	toferrorminus->Eval(tof_Cd[i]*1000)/1000;
    cout<<"tof = "<<tof_Cd[i]<<" +- "<<toferror_Cd_plus[i]<<" "<<toferror_Cd_minus[i] <<" us"<<endl;
  }
  
  TGraphAsymmErrors *gr_Cd = new TGraphAsymmErrors(6,  energy_Cd, tof_Cd, energy_Cd_error_minus, energy_Cd_error_plus, toferror_Cd_minus, toferror_Cd_plus); // tof vs e
  //TGraphAsymmErrors *gr_Cd = new TGraphAsymmErrors(6,  tof_Cd, energy_Cd, toferror_Cd_minus, toferror_Cd_plus, energy_error_minus, energy_error_plus); // e vs tof
  
  //double toferror_Cd[6] = {0};
  //double enerror_Cd[6] = {0};
  //TGraphErrors *gr_Cd = new TGraphErrors(6,  energy_Cd, tof_Cd,enerror_Cd, toferror_Cd);
	//TGraphErrors *gr_Cd = new TGraphErrors(6, tof_Cd, energy_Cd, toferror_Cd, enerror_Cd);
  gr_Cd->SetMarkerStyle(4);
  gr_Cd->GetYaxis()->SetTitle("Corrected Time of Flight [us]");
  gr_Cd->GetXaxis()->SetTitle("ENDF Energy [eV]");
  gr_Cd->Draw("ap");
  
  gr_Cd->Fit("f1","V");
//  gr_Cd->Fit("f1", "WQRN"); 
//  gr_Cd->Fit("f1", "RM+"); 
  
  f1->SetLineColor(2);
  //f1->Draw("same");
  TLegend *legend2 = new TLegend(0.3,0.65,0.85,0.85);
  legend2->AddEntry(gr_Cd,"ENDF Cd resonance","p");
  //legend2->AddEntry(f1,Form("L_{fit}=%f m, #DeltaT_{fit}=%f #mus", f1->GetParameter(0), f1->GetParameter(1)),"l");
  legend2->Draw("same");
	
  TCanvas *c2 = new TCanvas("c2","c2", 0 , 0, 800, 600);
  
  // argon and Al resonance
  TF1* f2 =  new TF1("f2", "[0]/3e2/sqrt(1.-1./(1.+x/939e6)/(1.+x/939e6))+[1]", 0, 1000); // tof vs e
  f2->SetNpx(10000);
  f2->SetParName(0, "L");
  f2->SetParName(1, "#DeltaT");
  f2->SetParameter(0, f1->GetParameter(0));
  f2->SetParameter(1, 0.);
  
  
  double energy_ArAl[16] = {57e3, 160e3, 217.085e3, 250e3, 389e3, 560e3, 5.83e3, 0.035e6, 0.087e6, 0.120e6, 0.128e6, 0.145e6, 0.191e6, 0.205e6, 0.272e6, 0.2843e6}; // endf energy
  double energy_ArAl_error_plus[16] = {0};
  double energy_ArAl_error_minus[16] = {0};
  //double tof_ArAl[8] = {19.2836, 11.128, 9.51627, 8.83372, 23.7886, 14.9917, 12.8768, 11.4326}; // raw tof
  
  double tof_ArAl[16] = {19.207, 11.023, 9.483, 8.819, 7.03, 5.73, 59.41,  24.2,    15.0,    12.83,   12.47,   11.62,   10.14,   9.69,    8.43,    8.10}; // corrected tof assuming 64.1m
  //double toferror_Ar_Al[8] = {1.22647, 0.172354, 0.913465, 0.902365, 0.362603, 0.288447, 0.173506, 0.346215};
  //double enerror_Ar_Al[8] = {0};
  double toferror_ArAl_plus[16] = {0};
  double toferror_ArAl_minus[16] = {0};
  for(int i=0;i<16;i++) {
    toferror_ArAl_plus[i] = 	toferrorplus->Eval(tof_ArAl[i]*1000)/1000;
    toferror_ArAl_minus[i] = 	toferrorminus->Eval(tof_ArAl[i]*1000)/1000;
    cout<<"tof = "<<tof_ArAl[i]<<" +- "<<toferror_ArAl_plus[i]<<" "<<toferror_ArAl_minus[i] <<" us"<<endl;
  }
  
  //TGraphErrors *gr_Ar_Al = new TGraphErrors(8, tof_ArAl, energy_ArAl, toferror_ArAl, enerror_ArAl);
  TGraphAsymmErrors *gr_ArAl = new TGraphAsymmErrors(16,  energy_ArAl, tof_ArAl, energy_ArAl_error_minus, energy_ArAl_error_plus, toferror_ArAl_minus, toferror_ArAl_plus); // tof vs e
  
  double energy_Ar[6] = {57e3, 160e3, 217.085e3, 250e3, 389e3, 560e3};
  double tof_Ar[6] = {119.207, 11.023, 9.483, 8.819, 7.03, 5.73}; 
  TGraph *gr_Ar = new TGraph(6, energy_Ar, tof_Ar);
  
  double energy_Al[10] = {5.83e3, 0.035e6, 0.087e6, 0.120e6, 0.128e6, 0.145e6, 0.191e6, 0.205e6, 0.272e6, 0.2843e6};
  double tof_Al[10] =    {59.41,  24.2,    15.0,    12.83,   12.47,   11.62,   10.14,   9.69,    8.43,    8.10}; 
  TGraph *gr_Al = new TGraph(10, energy_Al, tof_Al);
  
  gr_ArAl->GetYaxis()->SetTitle("Corrected Time of Flight [us]");
  gr_ArAl->GetXaxis()->SetTitle("ENDF Energy [eV]");
  gr_ArAl->SetTitle("");
  gr_ArAl->Draw("ap");
  gr_ArAl->SetMarkerStyle(0);
  f2->FixParameter(0, f1->GetParameter(0));
  f2->SetParameter(1, 0.3);
  gr_ArAl->Fit("f2"); 
  f2->SetLineColor(2);
  //f2->SetLineStyle(2);  
  f2->Draw("same");
                       
  gr_Ar->SetMarkerStyle(4);  
  gr_Al->SetMarkerStyle(25);    
  gr_Ar->Draw("psame");   
  gr_Al->Draw("psame");   
  
  TLegend *legend = new TLegend(0.3,0.65,0.75,0.85);
  legend->AddEntry(gr_Ar,"ENDF Ar resonance","p");
  legend->AddEntry(gr_Al,"ENDF Al resonance","p");
  //legend->AddEntry(f,"E = (72.3*L/t)^{2}, L_{fit}=62.1 m","l");
  //legend->AddEntry(f1,"E = (72.3*0.0651/(t+#DeltaT)^{2}, #DeltaT_{fit}=0.5 #mus","l");
  //legend->AddEntry(f2,Form("L_{fit}=%f m ", f2->GetParameter(0)),"");
  //legend->AddEntry(f2,Form("#DeltaT_{fit}=%f #mus", f2->GetParameter(1)),"");
  legend->Draw("same");
  
  // All resonances
  //TF1* f3 =  new TF1("f3", "1e6*(sqrt(1.0 / (1 - pow(([0] / (x+[1])) / 3e2, 2))) - 1.0)*939", 0, 1000); 
  TF1* f3 =  new TF1("f3", "[0]/3e2/sqrt(1.-1./(1.+x/939e6)/(1.+x/939e6))+[1]", 0, 1000); // tof vs e
  f3->SetNpx(10000);
  f3->SetParName(0, "L");
  f3->SetParName(1, "#DeltaT");
  f3->SetParameter(0, f1->GetParameter(0));
  f3->SetParameter(1, f2->GetParameter(1));
  
  double energy[22] = {57e3, 160e3, 217.085e3, 250e3, 389e3, 560e3, 5.83e3, 0.035e6, 0.087e6, 0.120e6, 0.128e6, 0.145e6, 0.191e6, 0.205e6, 0.272e6, 0.2843e6, 27, 67, 85.4, 89.7, 164.4, 192.4};
  //double tof[14] = {19.2836, 11.128, 9.51627, 8.83372, 23.7886, 14.9917, 12.8768, 11.4326, 876.549, 562.846, 499.246, 486.112, 358.753, 331.081}; //raw
  double tof[22] = {19.207, 11.023, 9.483, 8.819, 7.03, 5.73, 59.41,  24.2,    15.0,    12.83,   12.47,   11.62,   10.14,   9.69,    8.43,    8.10,  875.868, 562.697, 498.850, 486.092, 358.498, 330.888}; //corrected
  //double toferror[14] = {1.22647, 0.172354, 0.913465, 0.902365, 0.362603, 0.288447, 0.173506, 0.346215, 1.41421e-3, 8.01221e-2, 6.95158e-2, 3.19011e-2, 6.98472e-2, 8.60484e-2};
  //double enerror[14] = {0};
  
  double energy_error_plus[22] = {0};
  double energy_error_minus[22] = {0};
  
  double toferror_plus[22] = {0};
  double toferror_minus[22] = {0};
  for(int i=0;i<22;i++) {
    toferror_plus[i] = 	toferrorplus->Eval(tof[i]*1000)/1000;
    toferror_minus[i] = 	toferrorminus->Eval(tof[i]*1000)/1000;
    //cout<<"tof = "<<tof_ArAl[i]<<" +- "<<toferror_plus[i]<<" "<<toferror_minus[i] <<" us"<<endl;
  }
  
  //TGraphErrors *gr = new TGraphErrors(14, tof, energy, toferror, enerror);
  TGraphAsymmErrors *gr = new TGraphAsymmErrors(22,  energy, tof, energy_error_minus, energy_error_plus, toferror_minus, toferror_plus); // tof vs e
  
  TCanvas *c3 = new TCanvas("c3","c3", 0 , 0, 800, 600);
  c3->SetLogx();
  c3->SetLogy();
  gr->SetTitle("");
  gr->Draw("ap");
  gr->Fit("f3"); 
  f3->Draw("same");
  gr->GetYaxis()->SetTitle("Corrected Time of Flight [us]");
  gr->GetXaxis()->SetTitle("ENDF Energy [eV]");
  gr->GetYaxis()->SetRangeUser(1, 1e4);
  gr->GetXaxis()->SetRangeUser(10, 1e6);
  
}