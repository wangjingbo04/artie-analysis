#include "AtlasStyle.C"
void xsec_mixture()
{
	gROOT->Reset();
  SetAtlasStyle();
   gStyle->SetOptStat(0);
   
   double energy;
   double xsection;
   double xsection_error;
   int counter = 0;
   std::string xsecData1 = "xsec_tot_O.dat";
   std::string xsecData2 = "xsec_tot_N.dat";
   	
   double density_nat = 1.3954; //g/cm3
   	
   double atomNumber1 = 14.007;
   double density1 = 0.0012506; 
   double massPercent1 = 0.79;
   double atomsPerGram1 = density1/atomNumber1*6.02e23;
   
   
   double atomNumber2 = 15.999;
   double density2 = 0.001429;
   double massPercent2 = 0.20; 
   double atomsPerGram2 = density2/atomNumber2*6.02e23;
   
   double atomNumber3 = 36;
   double density3 = density_nat*36./39.985398;
   double massPercent3 = 0.003336;
   double atomsPerGram3 = density3/atomNumber3*6.02e23;
   
   

   // Open files
     
   
   
   // Ar-40
   TGraph *gAr40 = new TGraph();
   std::ifstream f1(xsecData1, ios::in);
   while(!f1.eof() ) {
     f1>>energy>>xsection;
     if(energy<1e-3) continue;
     if(energy>1) break;
     gAr40->SetPoint(counter, energy*1000, xsection);
     counter++;
   }
   gAr40->SetNameTitle("Ar40", "Ar40");   
   gAr40->SetLineColor(1);                        
   gAr40->SetLineWidth(2);  
   counter = 0;                      

   // Ar-38
   TGraph *gAr38 = new TGraph();
   std::ifstream f2(xsecData2, ios::in);
   while(!f2.eof() ) {
     f2>>energy>>xsection;
     if(energy<1e-3) continue;
     if(energy>1) break;
     gAr38->SetPoint(counter, energy*1000, xsection);
     counter++;
     
   }
   gAr38->SetNameTitle("Ar38", "Ar38");  
   gAr38->SetLineColor(2);
   gAr38->SetLineWidth(2);
   counter = 0;
   
   // Ar-36
   TGraph *gAr36 = new TGraph();
   gAr36->SetNameTitle("Ar36", "Ar36");  
   std::ifstream f3(xsecData3, ios::in);
   while(!f3.eof() ) {
     f3>>energy>>xsection;
     if(energy<1e-3) continue;
     if(energy>1) break;
     gAr36->SetPoint(counter, energy*1000, xsection);
     counter++;
     
   }
   gAr36->SetLineColor(kBlue);
   gAr36->SetLineWidth(2);
   
   TCanvas *C = new TCanvas("C","canvas",800,600);
   C->SetLeftMargin(0.16);
   C->SetBottomMargin(0.18);
   C->SetFillStyle(0);
   C->SetFillColor(0);
   C->SetLogx();
   C->SetLogy();

   //gAr38->GetXaxis()->SetRangeUser(1e3,1e7);
         gAr38->GetYaxis()->SetRangeUser(0.1,1e7);
//         gAr38->GetYaxis()->SetLabelFont(43);
//         gAr38->GetYaxis()->SetLabelSize(30);
//         gAr38->GetYaxis()->SetLabelOffset(0.01);
//         gAr38->GetYaxis()->SetTitleFont(43);
//         gAr38->GetYaxis()->SetTitleSize(30);
         gAr38->GetYaxis()->SetTitleOffset(1.4);
         gAr38->GetYaxis()->SetNdivisions(505);
         gAr38->GetYaxis()->SetTitle("#sigma_{EL} [b]");
//         gAr38->GetXaxis()->SetLabelFont(43);
//         gAr38->GetXaxis()->SetLabelSize(30);
//         gAr38->GetXaxis()->SetLabelOffset(0.02);
//         gAr38->GetXaxis()->SetTitleFont(43);
//         gAr38->GetXaxis()->SetTitleSize(30);
         gAr38->GetXaxis()->SetTitleOffset(1.7);
         gAr38->GetXaxis()->SetNdivisions(505);
         gAr38->GetXaxis()->SetTitle("Neutron Energy [MeV]");
   gAr38->Draw();
    gAr36->Draw("same");
     gAr40->Draw("same");
     
     TLegend *lg = new TLegend(0.55,0.7,0.75,0.89);
  lg->SetTextSize(0.04);
  lg->SetFillColor(0);
  lg->SetTextSize(0.05); 
  lg->SetBorderSize(0);
           lg->AddEntry(gAr38, "^{38}Ar", "pl"); 
           lg->AddEntry(gAr36, "^{36}Ar", "pl"); 
           lg->AddEntry(gAr40, "^{40}Ar", "pl");   
           lg->Draw("same");
          
   // Winters' data
   TGraph *gArWinters = new TGraph();
   std::ifstream f4(xsecWinters, ios::in);
   cout<<"Winters' file open"<<endl;
   while(!f4.eof() ) {
     f4>>energy>>xsection>>xsection_error;
     if(energy/1000>1000) continue;
     if(energy/1000<1) break;
     gArWinters->SetPoint(counter, energy/1000, xsection);
     counter++;
   }
   
   gArWinters->SetNameTitle("Winters", "Winters");   
   //gArWinters->SetLineColor(2);                        
   //gArWinters->SetLineWidth(2); 
   counter = 0;         
   
   // calculate effective total cross-section
   
   double e = 57e-3;
   double xtot_1 = 0;
   double xtot_2 = 0;
   double xtot_3 = 0;
   double xtot_macro = 0;
   
   // number of atoms per cm3
   double mass_nat = density_nat;
   double mass_Ar40 = mass_nat * massPercent1;
   double mass_Ar38 = mass_nat * massPercent2;
   double mass_Ar36 = mass_nat * massPercent3;
   double NAr40 = mass_Ar40/40*6.02e23; //atoms/cm3
   double NAr38 = mass_Ar38/38*6.02e23; //atoms/cm3
   double NAr36 = mass_Ar36/36*6.02e23; //atoms/cm3
   
   cout<<"atoms/cm3 for (Ar40, Ar38, Ar36) = "<<NAr40<<", "<<NAr38<<", "<<NAr36<<endl;
   
   // get cross-section at 57 keV
   xtot_1 = gAr40->Eval(57);
   xtot_2 = gAr38->Eval(57);
   xtot_3 = gAr36->Eval(57);
   
   cout<<"cross-sections of (Ar40, Ar38, Ar36): "<<xtot_1<<", "<<xtot_2<<", "<<xtot_3<<" barn"<<endl;
   
   // macro cross-section
   xtot_macro = NAr40*xtot_1*1e-24 + NAr38*xtot_2*1e-24 + NAr36*xtot_3*1e-24;
   cout<<"interactions/cm of (Ar40, Ar38, Ar36): "<<NAr40*xtot_1*1e-24<<", "<< NAr38*xtot_2*1e-24<<", "<<NAr36*xtot_3*1e-24<<endl;
   cout<<"macro cross-section = "<<xtot_macro<<" interactions/cm"<<endl;
   
   // interaction length
   double l = 1./xtot_macro;
   
   // effective cross section    
   double x_effective = xtot_macro/1e-24/(NAr40+NAr38+NAr36);
   
   cout<<"Mean free path = "<<l/100<<" m"<<endl;
   cout<<"effective cross section = "<<x_effective<<" barn"<<endl;
   
   TGraph *gAr_nat = new TGraph();
   for(int i=0; i<10000; i++) { //from 1keV to 1000 keV
     // get cross-section at 57 keV
     xtot_1 = gAr40->Eval((i+1)*0.1);
     xtot_2 = gAr38->Eval((i+1)*0.1);
     xtot_3 = gAr36->Eval((i+1)*0.1);
     
     // macro cross-section
     xtot_macro = NAr40*xtot_1*1e-24 + NAr38*xtot_2*1e-24 + NAr36*xtot_3*1e-24;
     
     // interaction length
     l = 1./xtot_macro;
     
     // effective cross section    
     x_effective = xtot_macro/1e-24/(NAr40+NAr38+NAr36);
     
     gAr_nat->SetPoint(i, (i+1)*0.1, x_effective);
   }
   
   TCanvas *C2 = new TCanvas("C2","canvas",800,600);
   C2->SetLeftMargin(0.16);
   C2->SetBottomMargin(0.18);
   C2->SetFillStyle(0);
   C2->SetFillColor(0);
   C2->SetLogx();
   C2->SetLogy();
   
   gAr_nat->SetNameTitle("Ar-nat", "");  
   //gAr_nat->GetXaxis()->SetRangeUser(1e3,1e7);
   gAr_nat->GetYaxis()->SetRangeUser(1e-3,1e3);
   gAr_nat->GetYaxis()->SetTitleOffset(1.4);
   gAr_nat->GetYaxis()->SetNdivisions(505);
   gAr_nat->GetYaxis()->SetTitle("#sigma_{tot} [b]");
   gAr_nat->GetXaxis()->SetTitleOffset(1.7);
   gAr_nat->GetXaxis()->SetNdivisions(505);
   gAr_nat->GetXaxis()->SetTitle("Neutron Energy [keV]");
   gAr_nat->Draw("aL");
   gArWinters->Draw("Psame");
   
   TLegend *lg2 = new TLegend(0.55,0.7,0.75,0.89);
  lg2->SetTextSize(0.04);
  lg2->SetFillColor(0);
  lg2->SetTextSize(0.05); 
  lg2->SetBorderSize(0);
           lg2->AddEntry(gAr_nat, "ENDF: Ar-nat", "pl"); 
           lg2->AddEntry(gArWinters, "Winters' data", "pl");  
           lg2->Draw("same");
   

   // save to files
   TFile *fxsec = new TFile("xsec_tot_argon_nat.root","recreate");
   gAr40->Write();
   gAr38->Write();
   gAr36->Write();
   gAr_nat->Write();
   gArWinters->Write();
   fxsec->Write();
   fxsec->Close();
}
