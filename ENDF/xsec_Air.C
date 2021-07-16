#include "../ArtieStyle.C"
void xsec_Air()
{
	 gROOT->Reset();
   SetArtieStyle();
   gStyle->SetOptStat(0);
   
   double energy;
   double xsection;
   double xsection_error;
   int counter = 0;
   std::string xsecData1 = "xsec_tot_O.dat";
   std::string xsecData2 = "xsec_tot_N.dat";
   TString xsecData3 = "xsec_tot_argon_nat.root";
   	
   double density_nat = 1.3954; //g/cm3
   	
   double atomNumber1 = 14.007;
   double density1 = 0.0012506; 
   double massPercent1 = 0.79;
   double atomsPerGram1 = density1/atomNumber1*6.02e23;
   
   
   double atomNumber2 = 15.999;
   double density2 = 0.001429;
   double massPercent2 = 0.20; 
   double atomsPerGram2 = density2/atomNumber2*6.02e23;
   
   double atomNumber3 = 39.985398;
   double density3 = density_nat*36./39.985398;
   double massPercent3 = 0.01;
   double atomsPerGram3 = density3/atomNumber3*6.02e23;     

   // Oxygen-16
   TGraph *gOxygen = new TGraph();
   std::ifstream f1(xsecData1, ios::in);
   while(!f1.eof() ) {
     f1>>energy>>xsection;
     if(energy<1e-6) continue;
     if(energy>10) break;
     gOxygen->SetPoint(counter, energy*1e6, xsection);
     counter++;
   
   }
   gOxygen->SetNameTitle("Oxygen", "Oxygen");  
   gOxygen->SetLineColor(2);
   gOxygen->SetLineWidth(2);
   counter = 0;
   
   // Nitrogen-14
   TGraph *gNitrogen = new TGraph();
   std::ifstream f2(xsecData2, ios::in);
   while(!f2.eof() ) {
     f2>>energy>>xsection;
     if(energy<1e-6) continue;
     if(energy>10) break;
     gNitrogen->SetPoint(counter, energy*1e6, xsection);
     counter++;
     
   }
   gNitrogen->SetNameTitle("Nitrogen", "Nitrogen");  
   gNitrogen->SetLineColor(3);
   gNitrogen->SetLineWidth(3);
   counter = 0;
    
   // Ar-nat
    TFile *f3 = new TFile(xsecData3);	
   TGraph *gAr = (TGraph*)f3->Get("Ar-nat");          
   
   TCanvas *C = new TCanvas("C","canvas",800,600);
   C->SetLeftMargin(0.16);
   C->SetBottomMargin(0.18);
   C->SetFillStyle(0);
   C->SetFillColor(0);
   C->SetLogx();
   C->SetLogy();

   gOxygen->GetYaxis()->SetRangeUser(0.01,1e5);
   gOxygen->GetYaxis()->SetTitle("#sigma_{EL} [b]");
   gOxygen->GetXaxis()->SetTitle("Neutron Energy [eV]");
   gOxygen->Draw();  
   gNitrogen->Draw("same");
   gAr->Draw("same");
     
  TLegend *lg = new TLegend(0.55,0.7,0.75,0.89);
  lg->SetTextSize(0.04);
  lg->SetFillColor(0);
  lg->SetTextSize(0.05); 
  lg->SetBorderSize(0);
  lg->AddEntry(gOxygen, "Oxygen", "pl"); 
  lg->AddEntry(gNitrogen, "Nitrogen", "pl"); 
  lg->AddEntry(gAr, "Argon", "pl");   
  lg->Draw("same");   
   
   // calculate effective total cross-section
   
   double e = 57e-3;
   double xtot_1 = 0;
   double xtot_2 = 0;
   double xtot_3 = 0;
   double xtot_macro = 0;
   
   // number of atoms per cm3
   double mass_nat = density_nat;
   double mass_1 = mass_nat * massPercent1;
   double mass_2 = mass_nat * massPercent2;
   double mass_3 = mass_nat * massPercent3;
   double NAtom1 = mass_1/atomNumber1*6.02e23; //atoms/cm3
   double NAtom2 = mass_2/atomNumber2*6.02e23; //atoms/cm3
   double NAtom3 = mass_3/atomNumber3*6.02e23; //atoms/cm3
   
   cout<<"atoms/cm3 for (N, O, Air) = "<<NAtom1<<", "<<NAtom2<<", "<<NAtom3<<endl;
   
   // get cross-section at 57 keV
   xtot_1 = gOxygen->Eval(e);
   xtot_2 = gNitrogen->Eval(e);
   xtot_3 = gAr->Eval(e);
   
   cout<<"cross-sections of (Ar40, Ar38, Ar36): "<<xtot_1<<", "<<xtot_2<<", "<<xtot_3<<" barn"<<endl;
   
   // macro cross-section
   xtot_macro = NAtom1*xtot_1*1e-24 + NAtom2*xtot_2*1e-24 + NAtom3*xtot_3*1e-24;
   cout<<"interactions/cm of (Ar40, Ar38, Ar36): "<<NAtom1*xtot_1*1e-24<<", "<< NAtom2*xtot_2*1e-24<<", "<<NAtom3*xtot_3*1e-24<<endl;
   cout<<"macro cross-section = "<<xtot_macro<<" interactions/cm"<<endl;
   
   // interaction length
   double l = 1./xtot_macro;
   
   // effective cross section    
   double x_effective = xtot_macro/1e-24/(NAtom1+NAtom2+NAtom3);
   
   cout<<"Mean free path = "<<l/100<<" m"<<endl;
   cout<<"effective cross section = "<<x_effective<<" barn"<<endl;
   
   TGraph *gAir = new TGraph();
   for(int i=0; i<10000; i++) { //from 1keV to 1000 keV
     // get cross-section at 57 keV
     xtot_1 = gOxygen->Eval((i+1)*100); // 100 eV per step
     xtot_2 = gNitrogen->Eval((i+1)*100);
     xtot_3 = gAr->Eval((i+1)*100);
     
     // macro cross-section
     xtot_macro = NAtom1*xtot_1*1e-24 + NAtom2*xtot_2*1e-24 + NAtom3*xtot_3*1e-24;
     
     // interaction length
     l = 1./xtot_macro;
     
     // effective cross section    
     x_effective = xtot_macro/1e-24/(NAtom1+NAtom2+NAtom3);
     
     gAir->SetPoint(i, (i+1)*100, x_effective);
   }
   
   TCanvas *C2 = new TCanvas("C2","canvas",800,600);
   C2->SetLeftMargin(0.16);
   C2->SetBottomMargin(0.18);
   C2->SetFillStyle(0);
   C2->SetFillColor(0);
   C2->SetLogx();
   C2->SetLogy();
   
   gAir->SetNameTitle("Ar-nat", "");  
   gAir->GetXaxis()->SetRangeUser(1e3,1e7);
   //gAir->GetYaxis()->SetRangeUser(1e-3,1e3);
   gAir->GetYaxis()->SetTitleOffset(1.4);
   gAir->GetYaxis()->SetNdivisions(505);
   gAir->GetYaxis()->SetTitle("#sigma_{tot} [b]");
   gAir->GetXaxis()->SetTitleOffset(1.7);
   gAir->GetXaxis()->SetNdivisions(505);
   gAir->GetXaxis()->SetTitle("Neutron Energy [eV]");
   gAir->Draw("aL");
   

   // save to files
   TFile *fxsec = new TFile("xsec_tot_air.root","recreate");
   gOxygen->Write();
   gNitrogen->Write();
   gAr->Write();
   gAir->Write();
   fxsec->Write();
   fxsec->Close();
}
