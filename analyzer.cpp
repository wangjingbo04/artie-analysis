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
#include "TFile.h"
#include "TH1.h"
#include "TTree.h"

using namespace std;

stringstream amsg;

//Diagnostics
uint32_t T0_Counter=0;
uint32_t CoincCounts_per_100T0=0;

double previousT0=0.;
double previousCoinc=0.;

TTree* artie;
int det_flag;
double islow2, ifast2, tof2;
std::vector<uint16_t> wfm2;
double islow3, ifast3, tof3;
std::vector<uint16_t> wfm3;
double scaler_timestamp, t0s, Qbeam, clic;

int Create_Analyzer_Histograms(Input_Parameters input_params) {

        DANCE_Info("Analyzer","Creating Histograms");

        artie = new TTree("artie","");
        artie->Branch("det_flag",&det_flag,"det_flag/I");
        artie->Branch("islow2",&islow2,"islow2/D");
        artie->Branch("ifast2",&ifast2,"ifast2/D");
        artie->Branch("tof2",&tof2,"tof2/D");
        wfm2.clear();
        artie->Branch("wfm2",&wfm2);

        artie->Branch("islow3",&islow3,"islow3/D");
        artie->Branch("ifast3",&ifast3,"ifast3/D");
        artie->Branch("tof3",&tof3,"tof3/D");
        wfm3.clear();
        artie->Branch("wfm3",&wfm3);

        artie->Branch("scaler_timestamp",&scaler_timestamp,"scaler_timestamp/D");
        artie->Branch("t0s",&t0s,"t0s/D");
        artie->Branch("Qbeam",&Qbeam,"Qbeam/D");
        artie->Branch("clic",&clic,"clic/D");

        DANCE_Success("Analyzer","Created Histograms");
        return 0;

}

int Write_Analyzer_Histograms(TFile *fout, Input_Parameters input_params) {

        DANCE_Info("Analyzer","Writing Histograms");

        fout->cd();

        artie->Write();

        DANCE_Success("Analyzer","Wrote Histograms");
        return 0;
}

int Initialize_Analyzer(Input_Parameters input_params) {

        DANCE_Init("Analyzer","Initializing Analyzer");

        int func_ret = 0;

        func_ret = Create_Analyzer_Histograms(input_params);

        //Diagnostics
        T0_Counter=0;

        CoincCounts_per_100T0=0;

        return func_ret;
}

int Analyze_Data(std::vector<DEVT_BANK> eventvector, Input_Parameters input_params, Analysis_Parameters *analysis_params) {

        wfm2.clear();
        wfm3.clear();

        // double previousT0;
        if(eventvector.size()==1) {

                if(eventvector[0].ID == T0_ID) { // T0 event
                        analysis_params->events_analyzed++;
                        analysis_params->T0_events_analyzed++;
                        analysis_params->T0_entries_analyzed++;
                        double timestamp = eventvector[0].timestamp*1.E-9;
                        double timeBetweenT0s = timestamp-previousT0; // log10(eventvector[0].timestamp*1.e-9-previousT0)
                        if (timeBetweenT0s>59.9 && timeBetweenT0s<60.1) {
                                //double Qbeam = eventvector[0].Qbeam;
                                //double t0s = eventvector[0].t0s;
                                //double clic = eventvector[0].clic;
                                T0_Counter++;
                                previousT0 = timestamp;
                        }
                } // end t0 event

                std::vector<uint16_t> empty_wfm(eventvector[0].Ns,0);

                if(eventvector[0].ID == 2) { // Det 2 single-ended event
                        det_flag = 2;
                        islow2 = eventvector[0].Islow;
                        ifast2 = eventvector[0].Ifast;
                        tof2 = eventvector[0].TOF;
                        wfm2 = eventvector[0].wfm;

                        islow3 = -1.;
                        ifast3 = -1.;
                        tof3 = -1;
                        wfm3 = empty_wfm;

                        scaler_timestamp = eventvector[0].scaler_timestamp;
                        t0s = eventvector[0].t0s;
                        Qbeam = eventvector[0].Qbeam;
                        clic = eventvector[0].clic;

                        artie->Fill();
                } // end Det 2 single-ended event

                if(eventvector[0].ID == 3) { // Det 3 single-ended event
                        det_flag = 3;
                        islow3 = eventvector[0].Islow;
                        ifast3 = eventvector[0].Ifast;
                        tof3 = eventvector[0].TOF;
                        wfm3 = eventvector[0].wfm;

                        islow2 = -1.;
                        ifast2 = -1.;
                        tof2 = -1;
                        wfm2 = empty_wfm;

                        scaler_timestamp = eventvector[0].scaler_timestamp;
                        t0s = eventvector[0].t0s;
                        Qbeam = eventvector[0].Qbeam;
                        clic = eventvector[0].clic;

                        artie->Fill();
                } // end Det 3 single-ended event
        } // End of size = 1

        if(eventvector.size()==2) { // Coincidence events
                det_flag = 23;
                for(int i=0; i<2; i++) {
                        int cid = eventvector[i].ID;
                        if (cid==2) {
                                islow2 = eventvector[i].Islow;
                                ifast2 = eventvector[i].Ifast;
                                tof2 = eventvector[i].TOF;
                                wfm2 = eventvector[i].wfm;
                        }
                        if (cid==3) {
                                islow3 = eventvector[i].Islow;
                                ifast3 = eventvector[i].Ifast;
                                tof3 = eventvector[i].TOF;
                                wfm3 = eventvector[i].wfm;
                        }
                }
                scaler_timestamp = eventvector[0].scaler_timestamp;
                t0s = eventvector[0].t0s;
                Qbeam = eventvector[0].Qbeam;
                clic = eventvector[0].clic;

                artie->Fill();
        } // end of size = 2 loop

        return 0;
}
