#include "../ArtieStyle.C"

void TOF_Correction() {
	
	TCanvas *c[30];	
  TLegend *legend[30];
	
	// Set plot style
	SetArtieStyle();
	
  int sigma = 1;
  
  gStyle->SetPalette(54);

  //Read in the root file with the dT/T vs En for a 10m flight path from Mocko

  TFile *fModeratorResponse = new TFile("../../TOF_Corrections/resolution13a.root");

  TH2D *hModFunc = (TH2D*)fModeratorResponse->FindObjectAny("tally15");

  int ir= 0;
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
  c[ir]->SetLogx();
  c[ir]->SetLogy();
  hModFunc->SetNameTitle("ModeratorFunction_10m", "ModeratorFunction_10m");
  hModFunc->Draw("colz");
  gStyle->SetPalette(50);
  
  //dT is fixed for a given neutron energy and the time of flight is proportional to the flight path length so the ratio (T2 is TOF of non 10m flight path) dt/T2 = (dt/T1)*(T1/T2) which is like (dt/T1)*(L1/L2) (T1 is TOF for 10m flight path and L1 is 10m and L2 is some other distance)

  double ARTIE_FP_Length = 63.87; //meterss
  //double ARTIE_FP_Length = 64.25; //meters
  //double ARTIE_FP_Length = 65.01; //meters
  
  int nbinsx = hModFunc->GetNbinsX();  
  const int N = nbinsx+1;  //The plus 1 is to set a high data point 
  cout<<"nbinsx = "<<nbinsx<<endl;
  
  TH1D *hProjy[N];
  double centroid[N];
  double Energy[N];
  double Median[N];
  double Low[N];
  double High[N];

  //Median dt/T corrected for FP length
  double ARTIE_TOF[N];
  //Time of flight from neutron energy
  double ARTIE_Median[N];

  double ARTIE_Low[N];

  double ARTIE_High[N];


  //Moderation time
  double ARTIE_TOF_Moderation[N];

  //Time of flight plus moderation time
  double ARTIE_TOF_Measured[N];

  //Time of flight plus moderation time plus + error
  double ARTIE_TOF_Measured_Plus[N];

  //Time of flight plus moderation time plus - error
  double ARTIE_TOF_Measured_Minus[N];


  //Useful constants
  double MnCsquared = 939.56563; // MeV/c^2
  double speedoflight = 299792458.0; //m/s
  
  //Temp variables for calculating stuff
  double temp_cent=0;
  double temp_bin=0;
  double total_counts=0;
  double temp_counts=0;

  //Total Errors
  double ARTIE_TOF_Error_Plus[N];
  double ARTIE_TOF_Error_Minus[N];
  

  ARTIE_TOF_Measured[0] = ARTIE_TOF[0] = 100000000.0;  //1/10 of a second (beam is 20Hz so never should have TOF > 0.05s
  
  ARTIE_TOF_Measured_Plus[0] = 100000000.0+0.0014*100000000.0;  //1/10 of a second (beam is 20Hz so never should have TOF > 0.05s
  ARTIE_TOF_Measured_Minus[0] = 100000000.0-0.0004*100000000.0;  //1/10 of a second (beam is 20Hz so never should have TOF > 0.05s



  for(int eye=1; eye<N; eye++) {
    hProjy[eye] = hModFunc->ProjectionY(Form("hProjy_%d",eye),eye+1,eye+1); 
    Energy[eye] = hModFunc->GetXaxis()->GetBinCenter(eye+1);

    double kinematic_factor = TMath::Sqrt(TMath::Power(MnCsquared,2)+2*MnCsquared*Energy[eye]+TMath::Power(Energy[eye],2))/(speedoflight*TMath::Sqrt(Energy[eye])*TMath::Sqrt(2*MnCsquared+Energy[eye]));
    
    //double kinematic_factor = TMath::Sqrt( (MnCsquared) / (2 * Energy[eye] * TMath::Power(speedoflight,2)));
    
    ARTIE_TOF[eye] = kinematic_factor*ARTIE_FP_Length*1e9; //in ns
    
    temp_cent=0;
    temp_bin=0;
    total_counts=0;
    temp_counts=0;
    
    for(int jay=0; jay<hProjy[eye]->GetNbinsX(); jay++) {
      // cout<<hProjy[eye]->GetBinContent(jay+1)<<"  "<<hProjy[eye]->GetBinCenter(jay+1)<<endl;
      temp_cent += hProjy[eye]->GetBinContent(jay+1)*hProjy[eye]->GetBinCenter(jay+1);
      temp_bin += hProjy[eye]->GetBinContent(jay+1);
      total_counts += hProjy[eye]->GetBinContent(jay+1);
    }
    
    cout<<total_counts<<"  "<<temp_bin<<endl;
    
    //Determine the median
    for(int jay=0; jay<hProjy[eye]->GetNbinsX(); jay++) { 
      temp_counts += hProjy[eye]->GetBinContent(jay+1);
      if(temp_counts >= 0.5*total_counts) {
	      Median[eye] = hProjy[eye]->GetBinCenter(jay+1);
	      break;
      }
    }

    temp_counts =0;
    
    if(sigma==1) {
      //Determine the lower bound 1 sigma
      for(int jay=0; jay<hProjy[eye]->GetNbinsX(); jay++) { 
	      temp_counts += hProjy[eye]->GetBinContent(jay+1);
	      if(temp_counts >= 0.159*total_counts) {
	      Low[eye] = hProjy[eye]->GetBinCenter(jay+1);
	      break;
	      }
      }     
      temp_counts =0;      
      //Determine the upper bound 1 sigma
      for(int jay=0; jay<hProjy[eye]->GetNbinsX(); jay++) { 
	      temp_counts += hProjy[eye]->GetBinContent(jay+1);
	      if(temp_counts >= 0.841*total_counts) {
	        High[eye] = hProjy[eye]->GetBinCenter(jay+1);
	        break;
	      }
      }
    }
    if(sigma==2) {
       //Determine the lower bound 2 sigma
      for(int jay=0; jay<hProjy[eye]->GetNbinsX(); jay++) { 
	      temp_counts += hProjy[eye]->GetBinContent(jay+1);
	      if(temp_counts >= 0.025*total_counts) {
	      Low[eye] = hProjy[eye]->GetBinCenter(jay+1);
	      break;
	      }
      }
      
      temp_counts =0;
      
      //Determine the upper bound 2 sigma
      for(int jay=0; jay<hProjy[eye]->GetNbinsX(); jay++) { 
	      temp_counts += hProjy[eye]->GetBinContent(jay+1);
	      if(temp_counts >= 0.975*total_counts) {
	        High[eye] = hProjy[eye]->GetBinCenter(jay+1);
	        break;
	      }
      }
    }
    if(sigma==3) {
      //Determine the lower bound 3 sigma
      for(int jay=0; jay<hProjy[eye]->GetNbinsX(); jay++) { 
	      temp_counts += hProjy[eye]->GetBinContent(jay+1);
	      if(temp_counts >= 0.0015*total_counts) {
	        Low[eye] = hProjy[eye]->GetBinCenter(jay+1);
	        break;
	      }
      }
      
      temp_counts =0;
      
      //Determine the upper bound 3 sigma
      for(int jay=0; jay<hProjy[eye]->GetNbinsX(); jay++) { 
	      temp_counts += hProjy[eye]->GetBinContent(jay+1);
	      if(temp_counts >= 0.9985*total_counts) {
	        High[eye] = hProjy[eye]->GetBinCenter(jay+1);
	        break;
	      }
      }
    }
    
    centroid[eye] = temp_cent/temp_bin;
    
    //Scale the dTOF/TOF by the FP lengths 
    ARTIE_Median[eye] = Median[eye]*10.0/ARTIE_FP_Length;
      
    //Scale the error bars too
    ARTIE_Low[eye] = Low[eye]*10.0/ARTIE_FP_Length;
    
    ARTIE_High[eye] = High[eye]*10.0/ARTIE_FP_Length;

    //Calculate a measured TOF using the dt/TOF and theoretical TOF
    ARTIE_TOF_Measured[eye] = (1+ARTIE_Median[eye])*ARTIE_TOF[eye];
    
    //Calculate a measured TOF using the dt/TOF and theoretical TOF
    ARTIE_TOF_Measured_Plus[eye] = (1+ARTIE_High[eye])*ARTIE_TOF[eye];

    //Calculate a measured TOF using the dt/TOF and theoretical TOF
    ARTIE_TOF_Measured_Minus[eye] = (1+ARTIE_Low[eye])*ARTIE_TOF[eye];

    cout<<eye<<"  "<<Energy[eye]<<"  "<<centroid[eye]<<"  "<<Median[eye]<<" Low: "<<Low[eye]<<" High: "<<High[eye]<<"  "<< ARTIE_TOF_Measured[eye]<<"  ARTIE Low "<< ARTIE_TOF_Measured_Minus[eye]<<"  ARTIE High "<<ARTIE_TOF_Measured_Plus[eye] <<endl;
    
  }

  TGraph *gr = new TGraph(N,Energy,Median);
  TGraph *gr2 = new TGraph(N,Energy,centroid);
  TGraph *gr3 = new TGraph(N,Energy,Low);
  TGraph *gr4 = new TGraph(N,Energy,High);

  gr->SetMarkerStyle(21);
  gr->SetMarkerColor(2);
  gr2->SetMarkerStyle(20);
  gr2->SetMarkerColor(1);
  gr3->SetMarkerStyle(21);
  gr3->SetMarkerColor(7);
  gr4->SetMarkerStyle(21);
  gr4->SetMarkerColor(8);


//  //bug fix: median is scalted to flight path, but the moderator function is for 10m flight path. They shouldn't be plotted in the same figure
//  ir++;
//  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
//  c[ir]->SetLogx();
//  c[ir]->SetLogy();
//  gr->Draw("");
  gr->Draw("Psame");
  gr2->Draw("Psame");
  gr3->Draw("Psame");
  gr4->Draw("Psame");
  
  legend[ir] = new TLegend(0.3,0.65,0.75,0.85);
  legend[ir]->AddEntry(gr,"Median","p");
  legend[ir]->AddEntry(gr2,"Centroid","p");
  legend[ir]->AddEntry(gr3,"1-sigma low","p");
  legend[ir]->AddEntry(gr4,"1-sigma high","p");
  legend[ir]->Draw("same");

  TGraph *gARTIE = new TGraph(N-1,ARTIE_TOF_Measured,ARTIE_TOF);
  
  gARTIE->SetMarkerStyle(22);
  
  ir++;
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
  gARTIE->SetNameTitle("TOF_Corrections", "TOF_real vs TOF_measured");
  gARTIE->GetXaxis()->SetTitle("Measured TOF [ns]");
  gARTIE->GetYaxis()->SetTitle("Theoretical TOF [ns]");
  gARTIE->Draw("Al");

  
  for(int eye=0; eye<N-1; eye++) {
    cout<<Energy[eye]<<"  "<<ARTIE_TOF[eye]<<"  "<<ARTIE_TOF_Measured[eye]<<"  "<<ARTIE_TOF_Measured[eye]-ARTIE_TOF[eye]<<endl;    
    if(eye<N-1) {
      if(ARTIE_TOF_Measured[eye+1]>ARTIE_TOF_Measured[eye]) {
	      //non monotonic and thus a problem
	      cout<<"PROBLEM: "<<eye<<endl;
      }
    }
  }
  
  cout<<gARTIE->Eval(2000000)<<endl;

  
  TFile *fTOF_Correction = new TFile("TOF_Corrections.root","RECREATE");
  
  fTOF_Correction->cd();
  gr->Write();
  gr2->Write();
  gr3->Write();
  gr4->Write();
  gARTIE->Write();

  fTOF_Correction->Write();
  fTOF_Correction->Close();

  ofstream out;
  out.open("TOF_Corrections.txt");
  
  out<<N-1<<"\n";
  for(int eye=0; eye<N-1; eye++) {
    out<<ARTIE_TOF[eye]<<"  "<<ARTIE_TOF_Measured[eye]<<"\n";
  }
  out<<"ARTIE  ARTIE_Measured \n";

  out.close();

  //Deal with errors in TOF
 
  double ARTIE_Response_Error = 0;
  double Proton_Pulse_Error = 0;
  double ARTIE_Detector_Error = 0;

  if(sigma==1) {
    ARTIE_Response_Error = 0.587; //sigma in ns from time deviation plots
    // Solve(integrate(120-x,x)==4915.364342,x)
    Proton_Pulse_Error = 52.4036; //width in ns of the central part of the triangle where 68.2% lies (FWHM of triangle is 120 ns)
    ARTIE_Detector_Error = 1.79; //sigma in ns from detector time resolution
  }
  if(sigma==2) {
    ARTIE_Response_Error = 0.587*2.0; //sigma in ns from time deviation plots
     // Solve(integrate(120-x,x)==6872.398099,x)
    Proton_Pulse_Error = 94.4031; //width in ns of the central part of the triangle where 68.2% lies (FWHM of triangle is 120 ns)
    ARTIE_Detector_Error = 1.79*2.0; //sigma in ns from detector time resolution
  }
  if(sigma==3) {
    ARTIE_Response_Error = 0.587*3.0; //sigma in ns from time deviation plots
     // Solve(integrate(120-x,x)==7180.561462,x)
    Proton_Pulse_Error = 113.765; //width in ns of the central part of the triangle where 68.2% lies (FWHM of triangle is 120 ns)
    ARTIE_Detector_Error = 1.79*3.0; //sigma in ns from detector time resolution
  }


  //Set Energy 0
  Energy[0] = 0.5*MnCsquared/TMath::Power(speedoflight,2)*TMath::Power((ARTIE_FP_Length/(ARTIE_TOF[0]/1e9)),2);

  for(int eye=0; eye<N; eye++) {
    //Calculate ARTIE Error
    
    ARTIE_TOF_Error_Plus[eye] = TMath::Sqrt( TMath::Power(ARTIE_Response_Error,2) +
					     TMath::Power(Proton_Pulse_Error,2) + 
					     TMath::Power((ARTIE_TOF_Measured_Plus[eye]-ARTIE_TOF_Measured[eye]),2)+
					     29.14*29.14 +
					     TMath::Power(ARTIE_Detector_Error,2));
    
    ARTIE_TOF_Error_Minus[eye] = TMath::Sqrt( TMath::Power(ARTIE_Response_Error,2) +
					      TMath::Power(Proton_Pulse_Error,2) + 
					      TMath::Power((ARTIE_TOF_Measured_Minus[eye]-ARTIE_TOF_Measured[eye]),2)+
					      29.14*29.14+
					      TMath::Power(ARTIE_Detector_Error,2));
    
    cout<<eye<<" Energy: "<<Energy[eye]<<"  TOF: "<<ARTIE_TOF_Measured[eye]<<" + "<<ARTIE_TOF_Error_Plus[eye]<<" ("<<100*ARTIE_TOF_Error_Plus[eye]/ARTIE_TOF_Measured[eye]<<" %) /- "<<ARTIE_TOF_Error_Minus[eye]<<" ("<<100*ARTIE_TOF_Error_Minus[eye]/ARTIE_TOF_Measured[eye]<<" %)"<<endl; 
    
  }
  
  TGraph *gARTIE_Plus = new TGraph(N-1,ARTIE_TOF_Measured,ARTIE_TOF_Error_Plus);
  TGraph *gARTIE_Minus = new TGraph(N-1,ARTIE_TOF_Measured,ARTIE_TOF_Error_Minus);
  TGraph *gARTIE_Value_vs_Energy = new TGraph(N-1,Energy,ARTIE_TOF_Measured);

  ir++;
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
  gARTIE_Plus->SetTitle("TOF error");
  gARTIE_Plus->SetName("toferrorplus");
  gARTIE_Plus->SetMarkerColor(2);
  gARTIE_Plus->GetXaxis()->SetTitle("TOF_measured [ns]");
  gARTIE_Plus->GetYaxis()->SetTitle("Error [ns]");
  gARTIE_Plus->Draw("A*");
  gARTIE_Minus->SetMarkerColor(4);
  gARTIE_Minus->SetName("toferrorminus");
  gARTIE_Minus->Draw("*SAME");
  legend[ir] = new TLegend(0.3,0.7,0.65,0.85); 
  legend[ir]->AddEntry(gARTIE_Plus,"Plus error","p");
  legend[ir]->AddEntry(gARTIE_Minus,"Minus error","p");
  legend[ir]->Draw("same");
  

  //TCanvas *c3 = new TCanvas("c3","c3");
  //gARTIE_Value_vs_Energy->Draw("A*");

  //TCanvas *cTOF_vs_E= new TCanvas("TOF_vs_E","TOF_vs_E");
  ir++;
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
  gARTIE_Value_vs_Energy->SetTitle("Measured TOF vs Energy");
  gARTIE_Value_vs_Energy->Draw("A*");
  gARTIE_Value_vs_Energy->GetXaxis()->SetTitle("Energy [MeV]");
  gARTIE_Value_vs_Energy->GetYaxis()->SetTitle("Measured TOF [ns]");
  c[ir]->SetLogx();
  c[ir]->SetLogy();

  //  return 0;

  //Physics Histograms
  double x[5000];
  int NEbins=0;

  double NeutronE_From = 0.002e-6;
  double NeutronE_To = 5.0;
  double NeutronE_BinsPerDecade = 500.0;
    
  for(double lx=log10(NeutronE_From);lx<log10(NeutronE_To);lx=lx+(1./NeutronE_BinsPerDecade)){
    x[NEbins]=pow(10,lx);
    NEbins++;
  }
  NEbins--;

  
  const int NBINS = NEbins;

  double dE_dTOF[NBINS];
  double TOF_error_plus[NBINS];
  double TOF_error_minus[NBINS];
  double energy_val[NBINS];
  double TOF_val[NBINS];
  double sig_E_plus[NBINS];
  double sig_E_minus[NBINS];
  double sig_E_plus_percent[NBINS];
  double sig_E_minus_percent[NBINS];


  //Calculate Error in energy
  
  TH1D *hErrorPlus = new TH1D(Form("ErrorPlus_%dSigma",sigma),Form("ErrorPlus_%dSigma",sigma),NEbins,x);
  TH1D *hErrorMinus = new TH1D(Form("ErrorMinus_%dSigma",sigma),Form("ErrorMinus_%dSigma",sigma),NEbins,x);

  for(int eye=0; eye<NEbins; eye++) {

    //See what energy we want (in MeV)
    energy_val[eye] = hErrorPlus->GetXaxis()->GetBinCenter(eye+1);
    
    //Get the TOF from energy
    TOF_val[eye] = gARTIE_Value_vs_Energy->Eval(energy_val[eye]);

    
    //calculate derrivative of E WRT TOF
    dE_dTOF[eye] =  (MnCsquared / TMath::Power((speedoflight * 1e-9),2)) * TMath::Power(ARTIE_FP_Length,2) / TMath::Power(TOF_val[eye],3);
    
    //Get the errors for this TOF val
    TOF_error_plus[eye] = gARTIE_Plus->Eval(TOF_val[eye]);
    TOF_error_minus[eye] = gARTIE_Minus->Eval(TOF_val[eye]);

    //cout<<energy_val[eye]<<"  "<<TOF_val[eye]<<"  "<<TOF_error_plus[eye]<<" ("<<100*TOF_error_plus[eye]/TOF_val[eye]<<"%) "<<TOF_error_minus[eye]<<" ("<<100*TOF_error_minus[eye]/TOF_val[eye]<<"%) "<<"  "<<dE_dTOF[eye]<<endl;

    //Calculate Error in energy
    sig_E_plus[eye] = TMath::Sqrt( TMath::Power(TOF_error_plus[eye],2) * TMath::Power(dE_dTOF[eye],2));
    sig_E_minus[eye] = -1*TMath::Sqrt( TMath::Power(TOF_error_minus[eye],2) * TMath::Power(dE_dTOF[eye],2));



    sig_E_plus_percent[eye] = 100*sig_E_plus[eye]/energy_val[eye];
    sig_E_minus_percent[eye] = 100*sig_E_minus[eye]/energy_val[eye];

    hErrorPlus->Fill(energy_val[eye],sig_E_plus_percent[eye]);
    hErrorMinus->Fill(energy_val[eye],sig_E_minus_percent[eye]);
    cout<<energy_val[eye]<<"  "<<TOF_val[eye]<<"  "<<TOF_error_plus[eye]<<" ("<<100*TOF_error_plus[eye]/TOF_val[eye]<<"%) "<<TOF_error_minus[eye]<<" ("<<100*TOF_error_minus[eye]/TOF_val[eye]<<"%) "<<"  "<<dE_dTOF[eye]<<"  "<<sig_E_plus_percent[eye]<<"  "<<sig_E_minus_percent[eye]<<endl;

  } 

  //TCanvas *c1 = new TCanvas("Energy_Error","Energy_Error");

  ir++;
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
  //c[ir]->SetLogx();
  hErrorPlus->SetTitle("Energy uncertainty");
  hErrorPlus->SetLineColor(2);
  hErrorPlus->GetYaxis()->SetRangeUser(-5,8);
  hErrorPlus->GetXaxis()->SetRangeUser(0.01,0.1);
  hErrorPlus->GetXaxis()->SetTitle("E [MeV]");
  hErrorPlus->GetYaxis()->SetTitle("#DeltaE/E [%]");
  hErrorPlus->Draw("histl");
  hErrorMinus->SetLineColor(4);
  hErrorMinus->Draw("samehistl");
  legend[ir] = new TLegend(0.3,0.7,0.65,0.85);
  legend[ir]->AddEntry(hErrorPlus,"Positive energy error","l");
  legend[ir]->AddEntry(hErrorMinus,"Negative energy error","l");
  legend[ir]->Draw("samel");
  

  TFile *fTOF_Correction_error = new TFile(Form("Energy_Error_%dSigma.root",sigma),"RECREATE");

  gARTIE_Plus->Write();
  gARTIE_Minus->Write();
  hErrorPlus->Write();
  hErrorMinus->Write();
  fTOF_Correction_error->Write();
  fTOF_Correction_error->Close();


  
}





