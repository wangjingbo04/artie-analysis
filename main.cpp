//***************************//
//*  Christopher J. Prokop  *//
//*  cprokop@lanl.gov       *//
//*  main.cpp               *//
//*  Last Edit: 11/06/18    *//
//***************************//

//File includes
//C/C++ includes
#include <sys/time.h>
#include <stdint.h>
#include <stdlib.h>
#include <iomanip>
#include <zlib.h>
#include <bzlib.h>
#include <sys/time.h>
#include <iostream>
#include <fstream>
#include <sstream>
#include <sys/time.h>

#include "global.h"
#include "unpacker.h"
#include "analyzer.h"
#include "eventbuilder.h"

using namespace std;

stringstream mmsg;

int main(int argc, char *argv[]) {

        int func_ret=0;

        Analysis_Parameters analysis_params;
        for(int i=0; i<256; i++) {
                analysis_params.last_timestamp[i]=0;
                analysis_params.last_Islow[i]=65535;
                analysis_params.last_Eslow[i]=20;

                analysis_params.last_valid_timestamp[i]=0;
                analysis_params.last_valid_Islow[i]=65535;
                analysis_params.last_valid_Eslow[i]=20;

                analysis_params.entries_unpacked=0;
                analysis_params.entries_awaiting_timesort=0;
                analysis_params.entries_written_to_binary=0;
                analysis_params.entries_processed=0;
                analysis_params.entries_invalid=0;
                analysis_params.entries_built=0;
                analysis_params.events_built=0;

                analysis_params.entries_analyzed=0;
                analysis_params.DANCE_entries_analyzed=0;
                analysis_params.T0_entries_analyzed=0;
                analysis_params.He3_entries_analyzed=0;
                analysis_params.Li6_entries_analyzed=0;
                analysis_params.Bkg_entries_analyzed=0;
                analysis_params.U235_entries_analyzed=0;
                analysis_params.Unknown_entries=0;

                analysis_params.events_analyzed=0;
                analysis_params.DANCE_events_analyzed=0;
                analysis_params.T0_events_analyzed=0;
                analysis_params.He3_events_analyzed=0;
                analysis_params.Li6_events_analyzed=0;
                analysis_params.Bkg_events_analyzed=0;
                analysis_params.U235_events_analyzed=0;

                analysis_params.max_buffer_utilization=0;

                analysis_params.first_sort=true;
                analysis_params.event_building_active=false;
                analysis_params.smallest_timestamp=2.814749767e14; //this is the largest the clock can be on CAEN boards
                analysis_params.largest_timestamp=0;
        }

        Input_Parameters input_params;

        //Initialize input parameters
        input_params.Crystal_Blocking_Time=0;
        input_params.DEvent_Blocking_Time=0;
        input_params.Read_Binary=false;
        input_params.Write_Binary=false;
        input_params.Read_Simulation=false;
        input_params.Coincidence_Window=10;
        input_params.HAVE_Threshold=false;
        input_params.Energy_Threshold=0.15; //MeV
        input_params.FitTimeDev=0;
        input_params.QGatedSpectra=false;
        input_params.NQGates=0;
        input_params.IsomerSpectra=false;
        input_params.NIsomers=0;
        input_params.Evaluate_DeadTime=false;
        input_params.Artificial_TOF=0;
        input_params.Long_Gate=1000;
        input_params.Use_Firmware_FineTime=false;
        input_params.Analysis_Stage = 0;
        input_params.Buffer_Depth = 10;

        //Control things
        int RunNum=0;
        string pathtodata;
        string cfgfile;

        //Make sure the number of arguments is reasonable
        if(argc==2) {
                cfgfile = argv[1];
        }
        else if(argc==4) {
                pathtodata = argv[1];
                RunNum = atoi(argv[2]);
                cfgfile = argv[3];
        }
        else {
                DANCE_Error("Main","Too many or too few arguments provided. See README file");
                DANCE_Error("Main","for Stage 0: \"./DANCE_Analysis pathtodata runnumber cfgfile.cfg");
                return -1;
        }

        //Set the run number
        input_params.RunNumber = RunNum;

        //Display the run number
        mmsg.str(""); mmsg<<"Run Number: "<<input_params.RunNumber;
        DANCE_Info("Main",mmsg.str());

        DANCE_Info("Main","Opening Configuration File");

        ifstream cfgf;
        cfgf.open(cfgfile.c_str());

        if(cfgf.is_open()) {
                mmsg.str(""); mmsg<<"Configuration File "<<cfgfile.c_str()<<" is Open";
                DANCE_Success("Main",mmsg.str());

                string item;
                while(!cfgf.eof()) {
                        cfgf>>item;
                        if(item.compare("Coincidence_Window") == 0) {
                                cfgf>>input_params.Coincidence_Window;
                        }
                        if(item.compare("Read_Binary") == 0) {
                                cfgf>>input_params.Read_Binary;
                        }
                        if(item.compare("Write_Binary") == 0) {
                                cfgf>>input_params.Write_Binary;
                        }
                        if(item.compare("Read_Simulation") == 0) {
                                cfgf>>input_params.Read_Simulation;
                        }
                        if(item.compare("Simulation_File_Name") == 0) {
                                cfgf>>input_params.Simulation_File_Name;
                        }
                        if(item.compare("Crystal_Blocking_Time") == 0) {
                                cfgf>>input_params.Crystal_Blocking_Time;
                        }
                        if(item.compare("DEvent_Blocking_Time") == 0) {
                                cfgf>>input_params.DEvent_Blocking_Time;
                        }
                        if(item.compare("HAVE_Threshold") == 0) {
                                cfgf>>input_params.HAVE_Threshold;
                        }
                        if(item.compare("Energy_Threshold") == 0) {
                                cfgf>>input_params.Energy_Threshold;
                        }
                        if(item.compare("FitTimeDev") == 0) {
                                cfgf>>input_params.FitTimeDev;
                        }
                        if(item.compare("DataFormat") == 0) {
                                cfgf>>input_params.DataFormat;
                        }
                        if(item.compare("NQGates") == 0) {
                                cfgf>>input_params.NQGates;
                                for(int i=0; i<2*input_params.NQGates; i++) {
                                        cfgf >> input_params.QGates[i];
                                }
                        }
                        if(item.compare("NIsomers") == 0) {
                                cfgf>>input_params.NIsomers;
                                for(int i=0; i<input_params.NIsomers; i++) {
                                        cfgf >> input_params.IsomerPromptQGates[2*i] >> input_params.IsomerPromptQGates[2*i+1];
                                        cfgf >> input_params.IsomerPromptMclGates[2*i] >> input_params.IsomerPromptMclGates[2*i+1];
                                        cfgf >> input_params.IsomerPromptTOFGates[2*i] >> input_params.IsomerPromptTOFGates[2*i+1];
                                        cfgf >> input_params.IsomerDelayedQGates[2*i] >> input_params.IsomerDelayedQGates[2*i+1];
                                        cfgf >> input_params.IsomerDelayedMclGates[2*i] >> input_params.IsomerDelayedMclGates[2*i+1];
                                        cfgf >> input_params.IsomerDelayedTOFGates[2*i] >> input_params.IsomerDelayedTOFGates[2*i+1];
                                }
                        }

                        if(item.compare("JMOD_Background") == 0) {
                                cfgf>>input_params.JMOD_Background;
                        }

                        if(item.compare("Evaluate_DeadTime") == 0) {
                                cfgf>>input_params.Evaluate_DeadTime;
                        }

                        if(item.compare("Artificial_TOF") == 0) {
                                cfgf>>input_params.Artificial_TOF;
                        }
                        if(item.compare("DetectorLoad_FileName") == 0) {
                                cfgf>>input_params.DetectorLoad_FileName;
                        }
                        if(item.compare("DetectorLoad_HistName") == 0) {
                                cfgf>>input_params.DetectorLoad_HistName;
                        }
                        if(item.compare("Long_Gate") == 0) {
                                cfgf>>input_params.Long_Gate;
                        }
                        if(item.compare("Use_Firmware_FineTime") == 0) {
                                cfgf>>input_params.Use_Firmware_FineTime;
                        }
                        if(item.compare("Analysis_Stage") == 0) {
                                cfgf>>input_params.Analysis_Stage;
                        }
                        if(item.compare("Buffer_Depth") == 0) {
                                cfgf>>input_params.Buffer_Depth;
                        }
                }

                //Set the bool for QGates
                if(input_params.NQGates>0) {
                        input_params.QGatedSpectra = true;
                }
                else {
                        input_params.QGatedSpectra = false;
                }

                //Set the bool for Isomers
                if(input_params.NIsomers>0) {
                        input_params.IsomerSpectra = true;
                }
                else {
                        input_params.IsomerSpectra = false;
                }

                mmsg.str(""); mmsg<<"Read Configuration File: "<<cfgfile;
                DANCE_Success("Main",mmsg.str());

                cout<<"Analysis Stage: "<<input_params.Analysis_Stage<<endl;
                cout<<"Coincidence Window: "<<input_params.Coincidence_Window<<endl;
                cout<<"Read Binary: "<<input_params.Read_Binary<<endl;
                cout<<"Write Binary: "<<input_params.Write_Binary<<endl;
                cout<<"Read Simulation: "<<input_params.Read_Simulation<<endl;
                if(input_params.Read_Simulation) {
                        cout<<"Simulated File Name: "<<input_params.Simulation_File_Name<<endl;
                }

                cout<<"Buffer Depth: "<<input_params.Buffer_Depth<<" seconds"<<endl;

                cout<<"Crystal Blocking Time: "<<input_params.Crystal_Blocking_Time<<endl;
                cout<<"DANCE Event Blocking Time: "<<input_params.DEvent_Blocking_Time<<endl;
                cout<<"Have Threshold: "<<input_params.HAVE_Threshold<<endl;
                cout<<"Energy Threshold: "<<input_params.Energy_Threshold<<endl;
                cout<<"Fit Time Deviations: "<<input_params.FitTimeDev<<endl;
                cout<<"Data Format: "<<input_params.DataFormat<<endl;
                cout<<"Number of Q-Value Gates: "<<input_params.NQGates<<endl;

                for(int i=0; i<input_params.NQGates; i++) {
                        cout<<"Q-Value Gate "<<i<<": "<<input_params.QGates[2*i]<<" to "<<input_params.QGates[2*i+1]<<" MeV"<<endl;
                }

                for(int i=0; i<input_params.NIsomers; i++) {
                        cout<<"Isomer Gate "<<i<<endl;
                        cout<<"Prompt :";
                        cout<<"  ESum from: "<<input_params.IsomerPromptQGates[2*i]<<" to "<<input_params.IsomerPromptQGates[2*i+1]<<" MeV";
                        cout<<"  Mcl from: "<<input_params.IsomerPromptMclGates[2*i]<<" to "<<input_params.IsomerPromptMclGates[2*i+1];
                        cout<<"  TOF from: "<<input_params.IsomerPromptTOFGates[2*i]<<" to "<<input_params.IsomerPromptTOFGates[2*i+1]<<" ns"<<endl;
                        cout<<"Delayed :";
                        cout<<"  ESum from: "<<input_params.IsomerDelayedQGates[2*i]<<" to "<<input_params.IsomerDelayedQGates[2*i+1]<<" MeV";
                        cout<<"  Mcl from: "<<input_params.IsomerDelayedMclGates[2*i]<<" to "<<input_params.IsomerDelayedMclGates[2*i+1];
                        cout<<"  TOF from: "<<input_params.IsomerDelayedTOFGates[2*i]<<" to "<<input_params.IsomerDelayedTOFGates[2*i+1]<<" ns"<<endl;
                }
                cout<<"Long Gate (\"Minimum Time Between Crystal Hits\"): "<< input_params.Long_Gate<<endl;
                cout<<"Use Firmware Fine Time: "<<input_params.Use_Firmware_FineTime<<endl;
        }
        else { //If no configuration file then exit
                mmsg.str(""); mmsg<<"Failed to Read Configuration File: "<<cfgfile;
                DANCE_Error("Main",mmsg.str());
                return -1;
        }

        //make the file handle
        gzFile gz_in;

        //Figure out what we are reading in.
        //MIDAS Files have a .mid or .mid.gz ending and staged analysis files are .bin or .bin.gz

        //Name of the midas or bin file
        stringstream runname; runname.str();

        //MIDAS input
        if(input_params.Read_Binary == 0 && input_params.Read_Simulation == 0) {
                stringstream midasrunname;
                midasrunname.str();
                if(strcmp(input_params.DataFormat.c_str(),"caen2015") == 0) {
                        midasrunname << pathtodata << "/run" << std::setfill('0') << std::setw(6) << RunNum << ".mid";
                }
                else if(strcmp(input_params.DataFormat.c_str(),"caen2018") == 0) {
                        midasrunname << pathtodata << "/run" << std::setfill('0') << std::setw(6) << RunNum << ".mid";
                }

                mmsg.str(""); mmsg<<"Checking for: "<<midasrunname.str();
                DANCE_Info("Main",mmsg.str());

                //Look for uncompressed .mid files
                gz_in=gzopen(midasrunname.str().c_str(),"rb");

                //check to see if its open
                if(gz_in) {
                        mmsg.str(""); mmsg<<"File "<<midasrunname.str().c_str()<<" Found";
                        DANCE_Success("Main",mmsg.str());

                        runname << midasrunname.str();
                }
                else {
                        //look for compressed .mid.gz files
                        midasrunname << ".gz";

                        mmsg.str(""); mmsg<<"Checking for: "<<midasrunname.str();
                        DANCE_Info("Main",mmsg.str());

                        gz_in=gzopen(midasrunname.str().c_str(),"rb");
                        if(gz_in) {
                                mmsg.str(""); mmsg<<"File "<<midasrunname.str().c_str()<<" Found";
                                DANCE_Success("Main",mmsg.str());

                                runname << midasrunname.str();
                        }
                }
        }
        else {
                mmsg.str(""); mmsg<<"ERROR!";
                DANCE_Error("Main",mmsg.str());
                return -1;
        }

        //Make sure after all of that we have a file
        gz_in=gzopen(runname.str().c_str(),"rb");

        //check to see if its open
        if(!gz_in) {
                mmsg.str(""); mmsg<<"No Files for run "<<RunNum<< " Found. Exiting.";
                DANCE_Error("Main",mmsg.str());
                return -1;
        }

        //Time profiling stuff
        struct timeval tv;        // real time
        double begin, end, time_elapsed; // start,stop, elapsed time

        //start time
        gettimeofday(&tv,NULL);
        begin=tv.tv_sec+(tv.tv_usec/1.E+6);

        //Initialize Unpacker
        func_ret = Initialize_Unpacker(input_params);
        if(func_ret) {
                return func_ret;
        }
        //initialize eventbuilder
        func_ret = Initialize_Eventbuilder(input_params);
        if(func_ret) {
                return func_ret;
        }
        //Initialize analyzer
        func_ret = Initialize_Analyzer(input_params);
        if(func_ret) {
                return func_ret;
        }
        //Launch the upacker
        int events_analyzed = Unpack_Data(gz_in, begin, input_params, &analysis_params);

        mmsg.str(""); mmsg<<"Analysis Complete. Analyzed: "<<events_analyzed<<" Entries";
        DANCE_Success("Main",mmsg.str());

        //Print the time elapsed for the entire process
        gettimeofday(&tv,NULL);
        end=tv.tv_sec+(tv.tv_usec/1000000.0);
        time_elapsed = (double)(end-begin);;

        mmsg.str(""); mmsg<<"Time Elapsed: "<<time_elapsed<<" Seconds";
        DANCE_Info("Main",mmsg.str());

}
