#include "AtlasStyle.C"
void Ar40xsections()
{
	gROOT->Reset();
  SetAtlasStyle();
   gStyle->SetOptStat(0);
   
   double energy;
   double xsection;
   double xsection_error;
   int counter = 0;
   std::string ntot = "E4R4363_e4_tot.zvd.dat.txt";
   std::string nel = "E4R4363_e4_el.zvd.dat";
   	
   double density_nat = 1.3954; //g/cm3
   	
   
   // Ar-40
   TGraph *gAr40_tot = new TGraph();
   std::ifstream f1(ntot, ios::in);
   TString line;
   for(int i=0;i<11;i++){
   	 getline(f1, line);
   	 cout<<line<<endl;
   }
   
   while(!f1.eof() ) {
     f1>>energy>>xsection;
     if(energy<1e-3) continue;
     if(energy>1) break;
     gAr40_tot->SetPoint(counter, energy*1000, xsection);
     counter++;
   }
   gAr40_tot->SetNameTitle("Ar40_tot", "Ar40_tot");   
   gAr40_tot->SetLineColor(1);                        
   gAr40_tot->SetLineWidth(2);  
   counter = 0;                      

  
   TCanvas *C = new TCanvas("C","canvas",800,600);
   C->SetLeftMargin(0.16);
   C->SetBottomMargin(0.18);
   C->SetFillStyle(0);
   C->SetFillColor(0);
   C->SetLogx();
   C->SetLogy();

   gAr40_tot->Draw();
     
   TLegend *lg = new TLegend(0.55,0.7,0.75,0.89);
   lg->SetTextSize(0.04);
   lg->SetFillColor(0);
   lg->SetTextSize(0.05); 
   lg->SetBorderSize(0);
   lg->AddEntry(gAr38, "^{38}Ar", "pl"); 
   lg->AddEntry(gAr36, "^{36}Ar", "pl"); 
   lg->AddEntry(gAr40, "^{40}Ar", "pl");   
   lg->Draw("same");
          
  
}
