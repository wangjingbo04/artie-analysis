//******************************//
//*  Christopher J. Prokop     *//
//*  cprokop@lanl.gov          *//
//*  analyzer.cpp              *// 
//*  modified for DICER by jlu *//
//*  Last Edit: 09/17/2019     *//  
//******************************//

//File includes
#include "analyzer.h"

//C/C++ Includes
#include <iostream>
#include <fstream>
#include <sstream>
#include <math.h>

//ROOT Includes
#include "TRandom.h"
#include "TFile.h"
#include "TH1.h"
#include "TH2.h"
#include "TH3.h"
#include "TCutG.h"
#include "TGraph.h"
#include "TMath.h"  
#include "TTree.h"

using namespace std;

stringstream amsg;

//Events
DANCE_Event devent;      //DANCE Event
DANCE_Event devent2;     //Second DANCE Event for processing removed spectra
//Li6_Event li6event;      //Li6 Event

//Histograms
TH2D *hCoinCAEN;                      //coincidence matrix

//Time Diagnostics
TH1D *hEventLength;                   //length in ns of the event (diagnostic)
TH2D *hEventLength_Etot;              //ESum vs Event Legnth
TH2D *hEventLength_MCr;              //Mcr vs Event Legnth
TH2D *hEventTimeDist_Etot;              //ESum vs Event Legnth

TH1D *hTimeBetweenDEvents;            //time between subsequent DANCE events (ns)
TH3D *hTimeBetweenDEvents_ESum_Mcr;   //DANCE ESum vs time between subsequent DANCE events for Mcr==1
TH1D *hTimeBetweenT0s;                //time between T0s (ns)
TH1D *hTimeBetweenCoincs;                //time between T0s (ns)


TH2D *hCrystalIDvsTOF;                //TOF for each crystal 
TH1D *hCrystalTOF;                    //TOF for all crytals
TH2D *hCrystalIDvsTOF_Corr;           //corrected TOF for each crystal 
TH1D *hCrystalTOF_Corr; //TOF for all crytals
TH1D *hDANCE_Entries_per_T0;
TH1D *hDANCE_Events_per_T0;
TH1D *hCoincs_per_100T0;
TH1D *hCoincs_vs_100T0;

//Time Deviations
TH2D *hTimeDev_Rel0;  //Time deviations of all crystals to crystal 0
TH2D *hTimeDev;  //Time deviations relative to adjacent crystals


//Physics Spectra
TH1D *hCPH2;        // Pulse height det 2 - coincidence event  (DICER)
TH1D *hCPH3;        // Pulse height det 3 - coincidence event  (DICER)
TH1D *hPH2;         // Oulse height det 2 - not coinc
TH1D *hPH3;         // Pulse Height det 3 - not coinc
TH1D *hctof;        // TOF - coinc between 2 and 3 (use earliest time)
TH1D *hctof_corr;        // TOF - coinc between 2 and 3 (use earliest time)
TH1D *hctof_corr_hi;	    // TOF - high resolution
TH1D *htof2;        // TOF - det 2 (no coinc)
TH1D *htof3;        // TOF - det 3 (no coinc)
TH1D *htof2_corr;        // TOF - det 2 (no coinc)
TH1D *htof3_corr;        // TOF - det 3 (no coinc)
TH1D *hEn;          //Neutron Energy from dicer events
TH1D *hTOF;         //TOF for DICER coinc events
TH1D *ctofdiff23;
TH2F *hctofp2;	    // coinc tof vs PH2
TH2F *hctofp3;      // coinc tof ve ph3

TH1D *hctofEnergy;        // TOF -> Energy coinc between 2 and 3 (use earliest time)
TH1D *hctofLogEne;        // TOF -> LogEnergy coinc between 2 and 3 (use earliest time)


TH1D *hEn_corr;              //Neutron Energy from dance events
TH1D *hCrystal_En_corr;      //Neutron Energy from each crystal dance events
TH2D *hECrystal_En_corr;      //Neutron Energy from each crystal dance events
TH1D *hTOF_Corr;             //TOF for dance events


TH2D *hGamma_Mcr1;
TH2D *hGammaCalib_Mcr1;

// QGated spectra
TH3F *En_Ecl_Mcl_QGated[10]; //Max is 10 QGates. 
TH3F *En_Ecr_Mcr_QGated[10]; //Max is 10 QGates. 
TH3F *ID_Ecr_Mcr_QGated[10]; //Max is 10 QGates. 

//Isomer spectra
TH1D *hIsomer_Prompt[10];   //Prompt singles TOF spectrum
TH1D *hIsomer_Delayed[10];  //Delayed singles TOF spectrum
TH1D *hIsomer_TDiff[10];    //Delayed - Prompt spectrum
vector<double> Isomer_Prompt[10]; //Storage for Prompt TOFs
vector<double> Isomer_Delayed[10]; //Storage for Delayed TOFs

//3D Histograms
TH3F *En_Esum_Mcr;
TH3F *En_Esum_Mcr_Pileup;
TH3F *En_Esum_Mcr_NoPileup;

TH3F *hTOF_Esum_Mcr;

TH3F *hTOF_Esum_Mcr_Removed[Max_Gamma_Removed];
TH3F *hEn_Esum_Mcr_Removed[Max_Gamma_Removed];

TH3F *En_Ecr1_Ecr2_mcr2;
TH2F *En_Ecr1_mcr1;

TH3F *hEn_TimeBetweenCrystals_Mcr;  // En vs time between subsequent hits of the same crystal (ns) vs mcr

TH3F *hEn_Eg_Mcr;

//Beam Monitors
//Li6 Monitor
//TH1D *hLi6_TOF;  //Raw TOF for Li6 Monitor
//TH1D *hLi6_TOF_Corr; //corrected TOF for Li6 Monitor
//TH1D *hLi6_PulseHeight;  //Energy for Li6 Monitor
//TH1D *hLi6_En;  //Neutron Energy for Li6 Monitor 
//TH1D *hLi6_En_corr;  //Neutron Energy for Li6 Monitor (From corrected TOF)
//TH2D *hLi6_PSD; 
//TH1D *hLi6_Time_Between_Events; //Time between Li6 hits


TH1F *tof;



/* VARIABLES */
double last_timestamp_devent[256];        //This keeps track of the last timestamp valid or not
double last_energy_devent[256];           //This keeps track of the last timestamp valid or not

double last_devent_timestamp;       //This keeps track of the last DANCE event timestamp valid or not
double last_valid_devent_timestamp; //This keeps track of the last DANCE event timestamp that was valid



//Diagnostics
uint32_t T0_Counter=0;
uint32_t DANCE_Entries_per_T0=0;
uint32_t DANCE_Events_per_T0=0;
uint32_t CoincCounts_per_100T0=0;

double previousT0=0.;
double previousCoinc=0.;


vector<int> removed_crystals; 

TTree* artie;       
double ctof = 0;
double ctof_corr = 0;
double ctofEnergy = 0; 
double timestamp = 0; 
double dt23 = 0;
double dt23_corr = 0;   

// ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

int Create_Analyzer_Histograms(Input_Parameters input_params) {

// +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  
  DANCE_Info("Analyzer","Creating Histograms");

  //Make Histograms
  hCoinCAEN = new TH2D("CoinCAEN","CoinCAEN",162,0,162,162,0,162);  //coincidence matrix


  //Time Deviations
  hTimeDev_Rel0 = new TH2D("TimeDev_Rel0","TimeDev_Rel0",10000,-500,500,162,0,162);  //Time deviations relative to crystal 0
  hTimeDev = new TH2D("TimeDev","TimeDev",10000,-500,500,162,0,162);  //Time deviations

  //Diagnostics
  hEventLength = new TH1D("EventLength","EventLength",10000,0,100);
  hEventLength_Etot = new TH2D("EventLength_Etot","EventLength_Etot",1000,0,10,400,0,20);
  hEventLength_MCr = new TH2D("EventLength_MCr","EventLength_MCr",1000,0,10,30,0,30);
  hEventTimeDist_Etot = new TH2D("EventTimeDist_Etot","EventTimeDist_Etot",1000,0,10,400,0,20);

  hTimeBetweenDEvents = new TH1D("TimeBetweenDEvents","TimeBetweenDEvents",1000,0,10000);
  hTimeBetweenDEvents_ESum_Mcr = new TH3D("TimeBetweenDEvents_ESum_Mcr","TimeBetweenDEvents_ESum_Mcr",1000,0,10000,500,0,10,20,0,20);
  hTimeBetweenT0s = new TH1D("TimeBetweenT0s","TimeBetweenT0s [log10(s)]",100,-10.,10.);  //Time difference between T0 in log10(s)
  hTimeBetweenCoincs = new TH1D("TimeBetweenCoincs","TimeBetweenT0Coincs [log10(s)]",100,-10.,10.);  //Time difference between Coincs in log10(s)
  
  //RAW TOF
  hCrystalIDvsTOF = new TH2D("CrystalIDvsTOF","CrystalIDvsTOF",10000,0,1000000,162,0,162); //TOF for each crystal 
  hCrystalTOF = new TH1D("CrystalTOF","CrystalTOF",6000000,0,60000000);
  hTOF = new TH1D("TOF","TOF",6000000,0,60000000);
  //2D out to 1 ms

  //corrected TOF
  hCrystalIDvsTOF_Corr = new TH2D("CrystalIDvsTOF_Corrected","CrystalIDvsTOF_Corrected",10000,0,10000000,162,0,162); //TOF for each crystal 
  hCrystalTOF_Corr = new TH1D("CrystalTOF_Corrected","CrystalTOF_Corrected",600000,0,60000000);
  hTOF_Corr = new TH1D("TOF_Corrected","TOF_Corrected",6000000,0,60000000);
  //2D out to 1 ms

  hDANCE_Entries_per_T0 = new TH1D("DANCE_Entries_per_T0","DANCE_Entries_per_T0",100000,0,100000);
  hDANCE_Events_per_T0 = new TH1D("DANCE_Events_per_T0","DANCE_Events_per_T0",100000,0,100000);

  hCoincs_per_100T0 = new TH1D("Coincidences_per_100T0","Coincidences_per_100T0/5 [~Hz]",3600,0,18000);
  hCoincs_vs_100T0 = new TH1D("Coincidences_vs_100T0","Rate variation; Timestamp [s]; Coincidences_vs_100T0/5 [~Hz]",4320,0,6*3600.);
  
  //Gamma gated on Crystal Mult 1
  hGamma_Mcr1 = new TH2D("hGamma_Mcr1","hGamma_Mcr1",3500,0,70000,162,0,162);
  hGammaCalib_Mcr1 = new TH2D("hGammaCalib_Mcr1","hGammaCalib_Mcr1",2000,0.0,20.0,162,0,162);

 
    
  //Physics Histograms
  double x[5000];
  int NEbins=0;
  
  for(double lx=log10(NeutronE_From);lx<log10(NeutronE_To);lx=lx+(1./NeutronE_BinsPerDecade)){
    x[NEbins]=pow(10,lx);
    NEbins++;
  }
  NEbins--;

  // DICER histograms
  hCPH2 = new TH1D("CPH2","Coinc PH2",3500,0,70000);		// Coinc PH2
  hCPH3 = new TH1D("CPH3","Coinc PH3",3500,0,70000);		// Coinc PH3
  hPH2 = new TH1D("PH2","Single PH2",3500,0,70000);		// Singles PH2
  hPH3 = new TH1D("PH3","Single PH3",3500,0,70000);		// Singles PH2
  hctof= new TH1D("CTOF","raw Coinc23 TOF",100000,0.0,10.0e6);	// Tof - coinc 2,3
	hctof->GetXaxis()->SetTitle("TOF (ns)");
	hctof->GetXaxis()->CenterTitle();	
  hctof_corr= new TH1D("CTOF_Corr","corrected Coinc23 TOF",100000,0.0,10.0e6);	// Tof - coinc 2,3
	hctof_corr->GetXaxis()->SetTitle("TOF (ns)");
	hctof_corr->GetXaxis()->CenterTitle();	

  hctofEnergy = new TH1D("CTOF_Energy","CTOF_Energy",1000,0.,1.0e6);
	hctofEnergy->GetXaxis()->SetTitle("Energy [eV] from TOF");
	hctofEnergy->GetXaxis()->CenterTitle();		   
	
	// make variable bins for energy
  const int nbins=1000;        
  double xmin = 1.;
  double xmax = 1.e6;
  double *xbins    = new double[nbins+1];
  double xlogmin = TMath::Log10(xmin);
  double xlogmax = TMath::Log10(xmax);
  double dlogx   = (xlogmax-xlogmin)/((Double_t)nbins);
  for (int i=0;i<=nbins;i++) { 
     double xlog = xlogmin+ i*dlogx;
     xbins[i] = TMath::Exp( TMath::Log(10) * xlog ); 
  }
  
  hctofLogEne = new TH1D("CTOF_EneLogBin","CTOF_EneLogBin",nbins, xbins);
	hctofLogEne->GetXaxis()->SetTitle("Energy [eV] from TOF");
	hctofLogEne->GetXaxis()->CenterTitle();	   
	

  hctof_corr_hi=new TH1D("ctof_corr_hi","corrected Coinc23 TOF Hi Res",50000,0.0,100.0e3);	// Tof - coinc 2,3
	hctof_corr_hi->GetXaxis()->SetTitle("Coinc TOF ns (2 ns/chan)");	
  hctofp2 = new TH2F("hctofp2","Coinc TOF vs PH2",1000,0,1e6,500,0.0,50000.0);	// 2-D
 	hctofp2->GetXaxis()->SetTitle("TOF (ns)");
	hctofp2->GetXaxis()->CenterTitle();	
  hctofp2->GetYaxis()->SetTitle("pulse height");
	hctofp2->GetYaxis()->CenterTitle();
  hctofp3 = new TH2F("hctofp3","Coinc TOF vs PH3",1000,0,1e6,500,0.0,50000.0);	// 2-D
 	hctofp3->GetXaxis()->SetTitle("TOF (ns)");
	hctofp3->GetXaxis()->CenterTitle();	
  hctofp3->GetYaxis()->SetTitle("pulse height");
	hctofp3->GetYaxis()->CenterTitle();
  htof2= new TH1D("tof2","Single tof",100000,0.0,10.0e6);	// Singles - tof2
  htof3= new TH1D("tof3","Single tof",100000,0.0,10.0e6);	// Singles - tof3
  htof2_corr= new TH1D("tof2_corr","Single tof_corr",100000,0.0,10.0e6);	// Singles - tof2
  htof3_corr= new TH1D("tof3_corr","Single tof_corr",100000,0.0,10.0e6);	// Singles - tof3
  ctofdiff23=new TH1D("ctofdiff23","Coinc 2-3 diff",2000,-1000,1000); // Time differencee - two ends

  
  int NoOfEnergyBins=GammaE_NoOfBins;
  double *EtotBins=new double[NoOfEnergyBins+1];
  double *Mbins=new double[21];
  double *Tbins=new double[3001];
  
  for(int i=0;i<21;i++){
    Mbins[i]=i;
    //   Mbins[i]=0.5+1.*i;
  };
  
  for(int i=0;i<3001;i++){
    Tbins[i]=i*10.0;
  };
  

  double DEGamma=(GammaE_To-GammaE_From)/GammaE_NoOfBins;
  for(int i=0;i<NoOfEnergyBins+1;i++){
    //EtotBins[i]=i*16./128.;
    EtotBins[i]=GammaE_From+i*DEGamma;
  };

  //Beam Monitors
/************ Example (not currently used)
 
  hLi6_TOF = new TH1D("Li6_TOF","Li6_TOF",600000,0,60000000);  //Raw TOF for Li6 Monitor
  hLi6_TOF_Corr = new TH1D("Li6_TOF_Corrected","Li6_TOF_Corrected",600000,0,60000000); //corrected TOF for Li6 Monitor
  hLi6_PulseHeight = new TH1D("Li6_PulseHeight","Li6_PulseHeight",10000,0,100000);  //Energy for Li6 Monitor
  hLi6_PSD = new TH2D("Li6_PSD","Li6_PSD",600,0,60000,600,0,60000);  //Ifast vs late for Li6 Monitor
  hLi6_En = new TH1D("Li6_En","Li6_En",NEbins,x);  //Neutron Energy for Li6 Monitor 
  hLi6_En_corr = new TH1D("Li6_En_corrected","Li6_En_corrected",NEbins,x);  //Neutron Energy for Li6 Monitor (From corrected TOF)
  hLi6_Time_Between_Events = new TH1D("TimeBetweenLi6Events","TimeBetweenLi6Events",100000,0,10000000);



  // --- JU monitor histogram definitions ----------------------
  //     (keeping same name as previous for use in flux programs) (Also keeping as TH1F for compatability)
  hLi6_TOF_gated = new TH1F("h_tof_Li6_Triton","Li6 Gated",10000,0.0,1.0e+6);	// gated TOF
  hLi6_TOF_long_gated = new TH1F("h_tof_long_Li6_Triton","Li6 Long Gated",45000,0.0,4.5e7);
  // ------------------------------------------------------------
****************************/

  if(input_params.Analysis_Stage==1 || input_params.Read_Simulation==1) {

    hEn = new TH1D("En","En",NEbins,x); //Raw En
    hEn_corr = new TH1D("En_corr","En_corr",NEbins,x);  //corrected En 
    hCrystal_En_corr = new TH1D("Crystal_En_corr","Crystal_En_corr",NEbins,x);  //corrected En 
    hECrystal_En_corr = new TH2D("ECrystal_En_corr","ECrystal_En_corr",NEbins,x,NoOfEnergyBins,EtotBins);  //corrected En vs ECrystal

    En_Esum_Mcr=new TH3F("En_Etot_Mcr","En_Etot_Mcr",NEbins,x,NoOfEnergyBins,EtotBins,20,Mbins);
    En_Esum_Mcr_Pileup=new TH3F("En_Etot_Mcr_Pileup","En_Etot_Mcr_Pileup",NEbins,x,NoOfEnergyBins,EtotBins,20,Mbins);
    En_Esum_Mcr_NoPileup=new TH3F("En_Etot_Mcr_NoPileup","En_Etot_Mcr_NoPileup",NEbins,x,NoOfEnergyBins,EtotBins,20,Mbins);

    hTOF_Esum_Mcr=new TH3F("TOF_Etot_Mcr","TOF_Etot_Mcr",2000,0,1000000,NoOfEnergyBins,GammaE_From,GammaE_To,20,0,20);
    
    //Make a plot of energy 1 vs energy 2 for mcr==2 as a function of energy
    En_Ecr1_Ecr2_mcr2 = new TH3F("En_Ecr1_Ecr2_mcr2","En_Ecr1_Ecr2_mcr2",NEbins,x,NoOfEnergyBins,EtotBins,NoOfEnergyBins,EtotBins);
    En_Ecr1_mcr1 = new TH2F("En_Ecr1_mcr1","En_Ecr1_mcr1",NEbins,x,NoOfEnergyBins,EtotBins);

    hEn_TimeBetweenCrystals_Mcr = new TH3F("En_TimeBetweenCrystals_Mcr","En_TimeBetweenCrystals_Mcr",NEbins,x,3000,Tbins,20,Mbins);

    hEn_Eg_Mcr = new TH3F("En_Eg_Mcr","En_Eg_Mcr",NEbins,x,NoOfEnergyBins,EtotBins,20,Mbins);
    
#ifdef Make_Removed_Spectra
    for(int kay=0; kay<Max_Gamma_Removed; kay++) {
      //Same spectra but with one gamma ray at random thrown away
      hTOF_Esum_Mcr_Removed[kay]=new TH3F(Form("TOF_Etot_Mcr_%d_Removed",kay),Form("TOF_Etot_Mcr_%d_Removed",kay),2000,0,1000000,NoOfEnergyBins,GammaE_From,GammaE_To,20,0,20);
      hEn_Esum_Mcr_Removed[kay]=new TH3F(Form("En_Etot_Mcr_%d_Removed",kay),Form("En_Etot_Mcr_%d_Removed",kay),NEbins,x,NoOfEnergyBins,EtotBins,20,Mbins);
    } 
#endif

    if(input_params.QGatedSpectra) {
      
      for (int kay=0; kay<input_params.NQGates; kay++) {
	En_Ecl_Mcl_QGated[kay]=new TH3F(Form("En_Ecl_Mcl_ESum_Gated_%d",kay),
					Form("En_Ecl_Mcl_ESum_Gated_%2.2f_%2.2f",input_params.QGates[2*kay],input_params.QGates[2*kay+1]),
					NEbins,x,NoOfEnergyBins,EtotBins,20,Mbins);
      }

      for (int kay=0; kay<input_params.NQGates; kay++) {
	En_Ecr_Mcr_QGated[kay]=new TH3F(Form("En_Ecr_Mcr_ESum_Gated_%d",kay),
					Form("En_Ecr_Mcr_ESum_Gated_%2.2f_%2.2f",input_params.QGates[2*kay],input_params.QGates[2*kay+1]),
					NEbins,x,NoOfEnergyBins,EtotBins,20,Mbins);
      }
      
      for (int kay=0; kay<input_params.NQGates; kay++) {
	ID_Ecr_Mcr_QGated[kay]=new TH3F(Form("ID_Ecr_Mcr_ESum_Gated_%d",kay),
					Form("ID_Ecr_Mcr_ESum_Gated_%2.2f_%2.2f",input_params.QGates[2*kay],input_params.QGates[2*kay+1]),
					162,0,162,400,0,20,20,0,20);
      }
      
      //QGated Mcl_TOF out to 1 ms
   }

    if(input_params.IsomerSpectra) {
      
      for(int isom=0; isom<input_params.NIsomers; isom++) {
	hIsomer_Prompt[isom] = new TH1D(Form("Isomer_Prompt_%d",isom),
					Form("Isomer_Prompt_QGated_%2.2f_%2.2f_MclGated_%d_%d_TOFGated_%2.2f_%2.2f",
					     input_params.IsomerPromptQGates[isom*2],input_params.IsomerPromptQGates[isom*2+1],
					     input_params.IsomerPromptMclGates[isom*2],input_params.IsomerPromptMclGates[isom*2+1],
					     input_params.IsomerPromptTOFGates[isom*2],input_params.IsomerPromptTOFGates[isom*2+1]),
					input_params.IsomerPromptTOFGates[isom*2+1] - input_params.IsomerPromptTOFGates[isom*2],
					input_params.IsomerPromptTOFGates[isom*2],
					input_params.IsomerPromptTOFGates[isom*2+1]);
	  
	hIsomer_Delayed[isom] = new TH1D(Form("Isomer_Delayed_%d",isom),
					 Form("Isomer_Delayed_QGated_%2.2f_%2.2f_MclGated_%d_%d_TOFGated_%2.2f_%2.2f",
					      input_params.IsomerDelayedQGates[isom*2],input_params.IsomerDelayedQGates[isom*2+1],
					      input_params.IsomerDelayedMclGates[isom*2],input_params.IsomerDelayedMclGates[isom*2+1],
					      input_params.IsomerDelayedTOFGates[isom*2],input_params.IsomerDelayedTOFGates[isom*2+1]),
					 input_params.IsomerDelayedTOFGates[isom*2+1] - input_params.IsomerDelayedTOFGates[isom*2],
					 input_params.IsomerDelayedTOFGates[isom*2],
					 input_params.IsomerDelayedTOFGates[isom*2+1]);
	  
	hIsomer_TDiff[isom] = new TH1D(Form("Isomer_TDiff_%d",isom),
				       Form("Isomer_TDiff_Delayed_%d_minus_Prompt_%d",isom,isom),
				       (input_params.IsomerDelayedTOFGates[isom*2+1] - input_params.IsomerPromptTOFGates[isom*2+1])-(input_params.IsomerDelayedTOFGates[isom*2] - input_params.IsomerPromptTOFGates[isom*2]),
				       input_params.IsomerDelayedTOFGates[isom*2] - input_params.IsomerPromptTOFGates[isom*2],
				       input_params.IsomerDelayedTOFGates[isom*2+1] - input_params.IsomerPromptTOFGates[isom*2+1]);
	  
      } //End loop over number of isomers
    } //Check on isomers 
    
  }             
  
  artie = new TTree("artie","");                                       
  artie->Branch("ctof",&ctof,"ctof/D"); 
  artie->Branch("ctof_corr",&ctof_corr,"ctof_corr/D"); 
  artie->Branch("timestamp",&timestamp,"timestamp/D");  
  artie->Branch("dt23_corr",&dt23_corr,"dt23_corr/D");  
  artie->Branch("ctofEnergy",&ctofEnergy,"ctofEnergy/D");  
      
  
  DANCE_Success("Analyzer","Created Histograms");
  return 0;
  
}
// ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

//*************************************************************************************************

int Write_Analyzer_Histograms(TFile *fout, Input_Parameters input_params) {

//**************************************************************************************************
  
  DANCE_Info("Analyzer","Writing Histograms");

  fout->cd();

  hCoinCAEN->Write();
  hTimeDev_Rel0->Write();
  hTimeDev->Write();

  hEventLength->Write();
  hEventLength_Etot->Write();
  hEventLength_MCr->Write();
  hEventTimeDist_Etot->Write();

  hTimeBetweenDEvents->Write();
  hTimeBetweenDEvents_ESum_Mcr->Write();
  hTimeBetweenT0s->Write();
  hTimeBetweenCoincs->Write();

  hCrystalIDvsTOF_Corr->Write();
  hCrystalTOF_Corr->Write();
  hCrystalIDvsTOF->Write();
  hCrystalTOF->Write();

  hDANCE_Entries_per_T0->Write();
  hDANCE_Events_per_T0->Write();
  hCoincs_per_100T0->Write();
  hCoincs_vs_100T0->Write();


  if(input_params.Analysis_Stage==1 || input_params.Read_Simulation == 1) {
    // DICER histograms
    hCPH2-> Write();
    hCPH3-> Write();
    hctof->Write();
    hctof_corr-> Write();
    hctofEnergy-> Write();
    hctofLogEne-> Write();
    hctof_corr_hi->Write();
    hctofp2->Write();
    hctofp3->Write();
    hPH2 -> Write();
    hPH3 -> Write();
    htof2-> Write();
    htof3-> Write();
    htof2_corr-> Write();
    htof3_corr-> Write();
    ctofdiff23->Write();

    hTOF->Write();
    hTOF_Corr->Write();
    hEn->Write();
    hEn_corr->Write();
    hCrystal_En_corr->Write();
    hECrystal_En_corr->Write();

    En_Esum_Mcr->Write();
    En_Esum_Mcr_Pileup->Write();
    En_Esum_Mcr_NoPileup->Write();

    hTOF_Esum_Mcr->Write();

    hEn_TimeBetweenCrystals_Mcr->Write();

    hEn_Eg_Mcr->Write();

    if(input_params.QGatedSpectra) {
      for (int kay=0; kay<input_params.NQGates; kay++) {
	//En_Ecl_Mcl_QGated[kay]->Write();
      }
      for (int kay=0; kay<input_params.NQGates; kay++) {
	//En_Ecr_Mcr_QGated[kay]->Write();
      }
      for (int kay=0; kay<input_params.NQGates; kay++) {
	//ID_Ecr_Mcr_QGated[kay]->Write();
      }
    }

    if(input_params.IsomerSpectra) {
      for (int kay=0; kay<input_params.NIsomers; kay++) {
	//hIsomer_Prompt[kay]->Write();
  	//hIsomer_Delayed[kay]->Write();
   	//hIsomer_TDiff[kay]->Write();
      }
    }
  
  } //End check for stage 1


  //Beam Monitors
  
  //hLi6_TOF->Write();  //Raw TOF for Li6 Monitor
  //hLi6_TOF_Corr->Write(); //corrected TOF for Li6 Monitor
  //hLi6_PulseHeight->Write();  //Energy for Li6 Monitor
  //hLi6_En->Write();  //Neutron Energy for Li6 Monitor 
  //hLi6_En_corr->Write();  //Neutron Energy for Li6 Monitor (From corrected TOF)
  //hLi6_PSD->Write(); 
  //hLi6_Time_Between_Events->Write();
  artie->Write();  
  DANCE_Success("Analyzer","Wrote Histograms");
  return 0;
}
// ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


// ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

int Initialize_Analyzer(Input_Parameters input_params) {

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  DANCE_Init("Analyzer","Initializing Analyzer");
  
  int func_ret = 0;
  

  func_ret = Create_Analyzer_Histograms(input_params);
  
  for(int eye=0; eye<162; eye++) {
    last_timestamp_devent[eye]=0;
    last_energy_devent[eye]=0;

    last_devent_timestamp=0;
    last_valid_devent_timestamp=0;

  }

  //Diagnostics
  T0_Counter=0;

  DANCE_Entries_per_T0=0;
  DANCE_Events_per_T0=0;

  CoincCounts_per_100T0=0;

  return func_ret;
}
// ***********************************************************************************************

// ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

int Analyze_Data(std::vector<DEVT_BANK> eventvector, Input_Parameters input_params, Analysis_Parameters *analysis_params) {

// ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  int Crystal_Mult=0;

  //Initialize DANCE Event
  devent.Crystal_mult=0;
  devent.ESum=0;

  //No Physics events are valid until created
  devent.Valid=0;
  devent.pileup_detected=0;
  //li6event.Valid=0;
 
  //Event length
  hEventLength->Fill(eventvector[eventvector.size()-1].timestamp-eventvector[0].timestamp);
  hEventLength_MCr->Fill(eventvector[eventvector.size()-1].timestamp-eventvector[0].timestamp,eventvector.size());

  if(eventvector.size()==1){  
  	#ifdef Analyzer_Verbose  
  	//cout<<"analyzer.cpp: double previousT0"<<endl; //J. Wang
  	#endif
	  if(eventvector[0].ID == 200) { 	// T0 event  
	  	analysis_params->events_analyzed++;
      analysis_params->T0_events_analyzed++;
      analysis_params->T0_entries_analyzed++;
	  	hTimeBetweenT0s->Fill(eventvector[0].timestamp*1.e-9 - previousT0); // test
	  	//Fill Histos
      hDANCE_Entries_per_T0->Fill(T0_Counter,DANCE_Entries_per_T0);
      hDANCE_Events_per_T0->Fill(T0_Counter,DANCE_Events_per_T0);		
      //Reset Entries and Events per T0
      DANCE_Entries_per_T0=0;
      DANCE_Events_per_T0=0;
	  	if(T0_Counter%100==0) {       // test
	  	  //cout<<"----"<<endl;
	  	  hCoincs_per_100T0->Fill(CoincCounts_per_100T0/5.);
	  	  hCoincs_vs_100T0->Fill(eventvector[0].timestamp*1.e-9,CoincCounts_per_100T0/5.);
	  	  CoincCounts_per_100T0=0;
	  	}
      
      //Increment T0 counter
      T0_Counter++;
	  	previousT0=eventvector[0].timestamp*1.e-9;
    }
    
	  if(eventvector[0].ID == 2)		// Det 2 single-ended event
	  {
	  	hPH2 ->Fill(eventvector[0].Islow );
	  	htof2->Fill(eventvector[0].TOF );
	  }
    
	  if(eventvector[0].ID == 3)		// Det 3 single-ended event
	  {
	  	hPH3 ->Fill(eventvector[0].Islow );
	  	htof3->Fill(eventvector[0].TOF );
	  }
	}  // End of size = 1
  
  // Coincidence event
  if(eventvector.size()==2)	{ 
  	#ifdef Analyzer_Verbose  
  	//cout<<"analyzer.cpp: Coincidence event"<<endl; // J.Wang
  	#endif  
  	                                                     
	  
	  int vindex2 = 0;
	  int vindex3 = 0;
//	  double ctof = 0;
//	  double ctof_corr = 0;
//	  double ctofEnergy = 0;
	  for(int i=0; i<2; i++) {
	  	int vid = eventvector[i].ID;
	  	if(i==0) {
	  		ctof = eventvector[0].TOF; 
	  		ctof_corr = eventvector[0].TOF_Corr; 
	  		timestamp = eventvector[0].timestamp;
	      
	  		//ctofEnergy = pow(72.3*65.1/(ctof*1.e-3),2.);  
	  		ctofEnergy =  GetEnergyFromTOF(ctof_corr*1.e-3)*1000;
	  		artie->Fill();
	  		
	  		hctof->Fill(ctof);	// Fill TOF with first event
	  		hctof_corr->Fill(ctof_corr);	// Fill TOF with first event
	  		hctofEnergy->Fill(ctofEnergy);	// Fill TOF with first event
	  		hctofLogEne->Fill(ctofEnergy);	// Fill TOF with first event
	  		hctof_corr_hi->Fill(ctof_corr);
	    }
	  	if(vid==2) {
	  		hCPH2-> Fill(eventvector[i].Islow);	// Coinc histo
	  		hPH2 -> Fill(eventvector[i].Islow);	// Singles data
	  		htof2-> Fill(eventvector[i].TOF);
	  		htof2_corr-> Fill(eventvector[i].TOF_Corr);
	  		hctofp2->Fill(ctof,eventvector[i].Islow);
	  		vindex2 = i;
	    }
	  	if(vid==3) {
	  		hCPH3-> Fill(eventvector[i].Islow);	// Coinc histo
	  		hPH3 -> Fill(eventvector[i].Islow);	// Singles data
	  		htof3-> Fill(eventvector[i].TOF);
	  		htof3_corr-> Fill(eventvector[i].TOF_Corr);
	  		hctofp3->Fill(ctof,eventvector[i].Islow);
	  		vindex3 = i;
	    }
    }  // end of loop over 2 entries
	  dt23 = eventvector[vindex2].TOF - eventvector[vindex3].TOF;
	  dt23_corr = eventvector[vindex2].TOF_Corr - eventvector[vindex3].TOF_Corr;
	  //double dt23 = eventvector[vindex2].timestamp - eventvector[vindex3].timestamp;
	  ctofdiff23 -> Fill(dt23);
	  if(eventvector[vindex2].Valid ==1 && eventvector[vindex3].Valid ==1){
	    CoincCounts_per_100T0++;	// count rates
	    hTimeBetweenCoincs->Fill(log10(eventvector[vindex2].timestamp*1.e-9-previousCoinc)); // test
	    previousCoinc=eventvector[vindex2].timestamp*1.e-9;
	    //cout<<"Timestamp of event 2="<<eventvector[vindex2].timestamp<<" deltaT="<<deltaT<<" deltaT2="<<deltaT2<<endl;
	    //cout<<"Charge of events 2="<<eventvector[vindex2].Islow<<" and 3="<<eventvector[vindex3].Islow<<endl;
	  } 
	}  // end of size = 2 loop

  //Loop over event ---------------------------------------------------------------------- 
  for(uint32_t eye=0; eye<eventvector.size(); eye++) {
  	#ifdef Analyzer_Verbose 
    //cout<<"analyzer.cpp: Loop over event"<<endl; // J.Wang
    #endif
    //Fill ID histogram
    int id_eye=eventvector[eye].ID;
    //cout<<"analyzer.cpp: eventvector[eye].ID = "<<id_eye<<endl; 
    //this is t0
    if(id_eye==200) {

      analysis_params->events_analyzed++;
      analysis_params->T0_events_analyzed++;
      analysis_params->T0_entries_analyzed++;

      if(input_params.IsomerSpectra) {
	      for(int isom=0; isom<input_params.NIsomers; isom++) {
	        
	        for(int xx=0; xx<(int)Isomer_Prompt[isom].size(); xx++) {
	          for(int yy=0; yy<(int)Isomer_Delayed[isom].size(); yy++) {
	            
	            hIsomer_TDiff[isom]->Fill(Isomer_Delayed[isom][yy]-Isomer_Prompt[isom][xx]);	  
	            
	          } //end loop over delayed
	        } //end loop over prompt
	        
	        Isomer_Delayed[isom].clear();
	        Isomer_Prompt[isom].clear();
	        
	      } //end loop over isomers
      } //end check on isomers
      
      //Do some T0 diagnostics
      if(analysis_params->last_timestamp[T0_ID] > 0) {
	      hTimeBetweenT0s->Fill(eventvector[eye].TOF-analysis_params->last_timestamp[T0_ID]);
      }
      
      //Fill Histos
      hDANCE_Entries_per_T0->Fill(T0_Counter,DANCE_Entries_per_T0);
      hDANCE_Events_per_T0->Fill(T0_Counter,DANCE_Events_per_T0);
      
      //Reset Entries and Events per T0
      DANCE_Entries_per_T0=0;
      DANCE_Events_per_T0=0;
      
      //Incriment T0 counter
      T0_Counter++;
      
    }
   
    //beam monitors
    //Example (not currently used)     
     //Li6
    //if(id_eye == Li6_ID) {      
    //  analysis_params->Li6_entries_analyzed++;
      
    //  li6event.tof = eventvector[eye].TOF;
    //  li6event.tof_corr = eventvector[eye].TOF_Corr;
    //  li6event.Ifast = eventvector[eye].Ifast;
    //  li6event.Islow = eventvector[eye].Islow;
    //  li6event.Valid = 1; //li6 event now valid
      
    //Fill time Diagnostics
    //hLi6_Time_Between_Events->Fill(eventvector[eye].timestamp-analysis_params->last_timestamp[id_eye]);
    //}

    analysis_params->entries_analyzed++;
    
  } //end of eventvector loop

    //Handle various events and do some physics

    //DANCE Events
  if(devent.Valid == 1) {
  	#ifdef Analyzer_Verbose 
  	//cout<<"analyzer.cpp: DANCE Events"<<endl; // J. Wang
  	#endif
    
    //   cout<<"processing"<<"  "<<devent.pileup_detected<<endl;
    analysis_params->events_analyzed++;
    analysis_params->DANCE_events_analyzed++;
    
    if(input_params.Analysis_Stage==1 || input_params.Read_Simulation ==1 ) {
      
      
      if(analysis_params->last_timestamp[T0_ID] > 0) {
      
	       //   cout<<"DANCE Event: Mult: "<<devent.Crystal_mult<<"  TOF "<<devent.tof[0]<<endl;
         
	       //DANCE Event Diagnostics
	       DANCE_Events_per_T0++;
	       
	       //DEvent Blocking Time
	       if((devent.timestamp[0]-last_valid_devent_timestamp) < input_params.DEvent_Blocking_Time) {
	         devent.Valid=0;
	         cout<<"DEvent Blocked"<<endl;
	       }
	       
	       //Event not within blocking time
	       else {
	         if((devent.timestamp[0]-last_valid_devent_timestamp) < input_params.Coincidence_Window) {
	           cout<<RED<<" Too small of a time difference! "<<devent.timestamp[0]-last_devent_timestamp<<RESET<<endl;
	           // string stuff;
	           // cin>>stuff;
	         }
	         hTimeBetweenDEvents->Fill(devent.timestamp[0]-last_valid_devent_timestamp);
	         hTimeBetweenDEvents_ESum_Mcr->Fill(devent.timestamp[0]-last_valid_devent_timestamp,devent.ESum,devent.Crystal_mult);
         
	         //Update the last valid devent timestamp.  Same non-paralyzable model
	         last_valid_devent_timestamp=devent.timestamp[0];
	       }
            
	       //Set Last devent timestamp to current one
	       last_devent_timestamp=devent.timestamp[0];
         
         
	       //Calculate energies 
	       for(int kay=0; kay<devent.Crystal_mult; kay++) {   	
	         //Calculate the neutron energy    
	         devent.En[kay] = 0.5*939.565379e6*DANCE_FlightPath*DANCE_FlightPath/((devent.tof[kay])/1e9)/((devent.tof[kay])/1e9)/(2.997924589e8*2.997924589e8); 
	         //Calculate corrrected nuetron energy
	         devent.En_corr[kay] = 0.5*939.565379e6*DANCE_FlightPath*DANCE_FlightPath/((devent.tof_corr[kay])/1e9)/((devent.tof_corr[kay])/1e9)/(2.997924589e8*2.997924589e8); 
         
	         hEn_Eg_Mcr->Fill(devent.En_corr[kay],devent.Ecrystal[kay],devent.Crystal_mult,1);
         
	         //Fill TOF for each crystal
	         hCrystal_En_corr->Fill(devent.En_corr[kay],1);
	         hECrystal_En_corr->Fill(devent.En_corr[kay],devent.Ecrystal[kay],1);
         
	         //Fill the 2D spectrum of TOF vs Crystal
	         hCrystalIDvsTOF->Fill(devent.tof[kay],devent.Crystal_ID[kay],1);
	         hCrystalTOF->Fill(devent.tof[kay],1);
	       
	         //Fill the 2D spectrum of corrected TOF vs Crystal
	         hCrystalIDvsTOF_Corr->Fill(devent.tof_corr[kay],devent.Crystal_ID[kay],1);
	         hCrystalTOF_Corr->Fill(devent.tof_corr[kay],1);
	       
	       } //end loop over devent crystals
      } //end check of crystal mult and last_t0_timestamp
      else {
	      devent.Valid = 0;
      }
      
      //Handle various events and do some physics
      if(devent.Valid==1) {
      
	      //Fill TOF and En
	      hEn->Fill(devent.En[0],1);
	      hEn_corr->Fill(devent.En_corr[0],1);
	      hTOF->Fill(devent.tof[0]);
	      hTOF_Corr->Fill(devent.tof_corr[0]);
	      
	      double largesttimediff=0;
        
	      //Loop over the crystal mult
	      if(devent.Crystal_mult>1) {
	        for(int jay=0; jay<devent.Crystal_mult; jay++ )  {
	          
	          if(jay > 0) {
	            if(devent.timestamp[jay]-devent.timestamp[jay-1] > largesttimediff) {
	      	      largesttimediff = devent.timestamp[jay]-devent.timestamp[jay-1];	    
	            }
	          }
	        }
	      }
	      hEventTimeDist_Etot->Fill(largesttimediff,devent.ESum);
	      hEventLength_Etot->Fill(eventvector[eventvector.size()-1].TOF-eventvector[0].TOF,devent.ESum);
        
      } //end check of stage and simulation

    } //End of checking valid DANCE event



  } //Done checking for stage 1
  
  
/***********************  Example (not currenly used)
  //Li6 Beam Monitor Events
  if(li6event.Valid == 1) {
    
    analysis_params->events_analyzed++;
    analysis_params->Li6_events_analyzed++;

    if(analysis_params->last_timestamp[T0_ID] > 0) {
      //Fill Pulse Height Spectrum
      hLi6_PulseHeight->Fill(li6event.Islow);
      hLi6_PSD->Fill(li6event.Islow,li6event.Ifast);
   
      //Fill TOF spectra
      hLi6_TOF->Fill(li6event.tof);
      hLi6_TOF_Corr->Fill(li6event.tof_corr);

      // JU Histograms ----
      //if(li6event.Islow>17000.0 && li6event.Islow<24000.0)
      if(li6event.Islow>17000.0 && li6event.Islow<24000.0)	// Runs 10194 - 
	{
	  hLi6_TOF_gated -> Fill(li6event.tof);
	  hLi6_TOF_long_gated -> Fill(li6event.tof);
	}
      //-------------------
    } //end check over last t0 timestamp
    else {
      li6event.Valid=0;
    }
    //Handle various events and do some physics
    if(li6event.Valid==1) {
      //Calculate the neutron energy    
      li6event.En = 0.5*939.565379e6*Li6_FlightPath*Li6_FlightPath/((li6event.tof)/1e9)/((li6event.tof)/1e9)/(2.997924589e8*2.997924589e8); 
      //Calculate corrrected nuetron energy
      li6event.En_corr = 0.5*939.565379e6*Li6_FlightPath*Li6_FlightPath/((li6event.tof_corr)/1e9)/((li6event.tof_corr)/1e9)/(2.997924589e8*2.997924589e8); 
      hLi6_En->Fill(li6event.En);
      hLi6_En_corr->Fill(li6event.En_corr);
    } 
  }
************************************************/

  //Done with Event Processing
  return 0;

}       

//////////////////////////////////// Get energy from Time-of-Flight  ////////////////////////////////////
double GetEnergyFromTOF(double tof) {                                                                     
  double MN = 939.*1000.0;  // keV                                                                       
  double C  = 3.e2;         // m / us                                                                                                                                          
  //double L =  63.37;  // m  
  //double beta = (L / (tof+0.2748)) / C;  
  double L = 64.11;  // m                                                                             
  double beta = (L / (tof+0.325110)) / C;                                                                        
  double gamma = sqrt(1.0 / (1 - beta*beta));                                                            
  return (gamma - 1.0)*MN;                                                                               
}                                                                                                        