//***************************//
//*  Christopher J. Prokop  *//
//*  cprokop@lanl.gov       *//
//*  unpacker.cpp           *//
//*  Last Edit: 04/15/19    *//
//***************************//

//File includes
#include "global.h"
#include "unpacker.h"
#include "unpack_vx725_vx730.h"
#include "sort_functions.h"
#include "eventbuilder.h"
#include "structures.h"
#include "analyzer.h"

//C/C++ includes
#include <iostream>
#include <fstream>
#include <sstream>
#include <deque>
#include <vector>
#include <stdlib.h>
#include <sys/time.h>
#include <iomanip>
#include <string>

//ROOT includes
#include "TH1.h"
#include "TH3.h"
#include "TH2.h"
#include "TFile.h"
#include "TRandom.h"

using namespace std;

stringstream umsg;

//output diagnostics file
ofstream outputdiagnosticsfile;

//global unpacker variables
double TimeDeviations[200];

//holds the id of each detector from dancemap
int MapID[20][20];

//function return
int func_ret = 0;

int waveform_counter=0;
uint32_t time_start=0;
int Beam_lastTOT=0;
int T0s_lastTOT=0;
int CLIC_lastTOT=0;

//Histograms for Unpacker Things
int Create_Unpacker_Histograms(Input_Parameters input_params) {

        DANCE_Info("Unpacker","Creating Histograms");

        DANCE_Success("Unpacker","Created Unpacker Histograms");
        return 0;
}

int Write_Unpacker_Histograms(TFile *fout, Input_Parameters input_params) {

        DANCE_Info("Unpacker","Writing Histograms");

        fout->cd();

        DANCE_Success("Unpacker","Wrote Unpacker Histograms");
        return 0;
}

//Functions
int Make_DANCE_Map() {

        DANCE_Info("Unpacker","Reading DANCE Map");

        ifstream map;
        map.open(DanceMapFile);
        int m1,m2,m3;

        if(map.is_open()) {
                while(!map.eof()) {
                        map>>m1>>m2>>m3;
                        MapID[m2][m1]=m3;
                        if(map.eof()) {
                                break;
                        }
                }
                map.close();
                DANCE_Success("Unpacker","Created DANCE Map");
                return 0;
        }
        else {
                umsg.str(""); umsg<<"Could not Open DANCE Map File: "<<DanceMapFile;
                DANCE_Error("Unpacker",umsg.str());

                return -1;
        }
}

double Calculate_Fractional_Time(uint16_t waveform[], uint32_t Ns, uint8_t dual_trace, uint16_t model, Analysis_Parameters *analysis_params) {

        // CALCULATE THE LEADING EDGE using constant fraction "frac"
        uint32_t imin=0;
        double sigmin=1e9;
        double frac=0.2;
        double base=0.;
        uint32_t NNN=4;

        //loop over the waveform
        for(uint32_t i=0; i<Ns; i++) {

                //calculate the baseline
                if(i<NNN) {
                        base+=waveform[i];
                }

                //locate the minimum in the waveform (negative polarity so this is the max)
                if(waveform[i]<sigmin) {
                        sigmin=waveform[i];
                        imin=i;
                }
        }

        //Divide baseline by number of samples integrated
        base /= NNN;


        //Threshold set to a fraction of the pulse minimum
        double thr=(sigmin-base)*frac+base;

        //Fractional time initialized to zero
        double dT=0;

        //Go backward from the minimum i value
        for(int i=imin; i>1; i--) {

                //Look for where the waveform crosses the threshold
                if(waveform[i]<thr && waveform[i-1]>thr) {

                        //difference in the signal height about the crossing of the threshold
                        double dSig=waveform[i-1]-waveform[i];

                        //When there is no dual trace there is
                        if(!dual_trace && model == 730) {
                                if(dSig!=0) dT=(waveform[i-1]-thr)/dSig*2.+(i-1)*2.; // this is in ns
                                else dT=(i-1)*2.;
                        }
                        //When dual trace is on there is 4 ns between samples
                        else if((!dual_trace && model == 725) || (dual_trace && model ==730)) {
                                if(dSig!=0) dT=(waveform[i-1]-thr)/dSig*4.+(i-1)*4.; // this is in ns
                                else dT=(i-1)*4.;
                        }
                        else if(dual_trace && model == 725) {
                                if(dSig!=0) dT=(waveform[i-1]-thr)/dSig*8.+(i-1)*8.; // this is in ns
                                else dT=(i-1)*8.;
                        }
                        else {
                                stringstream umsg; umsg.str(""); umsg<<"Not sure what to do with dual trace: "<<dual_trace<<"  and model: "<<model;
                                DANCE_Error("Unpacker",umsg.str());

                                return -1;
                        }
                }
        }

        //Use dT to calculate the integral of the end of the waveform
        double wf_counter=0.;
        double integral=0.;
        for(int i=(int)dT/2.0+10; i<(int)Ns; i++) {
                integral += base-waveform[i];
                wf_counter++;
        }
        integral /= wf_counter;

        analysis_params->wf_integral=integral;

        return dT;
}

std::vector<uint16_t> getWFM(uint16_t waveform[], uint32_t Ns) {
        // naive and slow
        //vector<uint16_t> wfm_tmp;
        //for (uint32_t i=0; i<Ns; ++i) wfm_tmp.push_back(waveform[i]);
        // fast
        vector<uint16_t> wfm_tmp(waveform, waveform+Ns);

        return wfm_tmp;
}

int Unpack_Data(gzFile &gz_in, double begin, Input_Parameters input_params, Analysis_Parameters *analysis_params) {
        ofstream faillog;
        faillog.open("Readout_Status_Failures.txt", ios::app);

        //Boolean control variables
        bool run=true;

        //Structures to put data in
        deque<DEVT_BANK> datadeque; //Storage container for time sorted data

        DEVT_BANK *db_arr = new DEVT_BANK[BlockBufferSize];

        //CAEN 2018 unpacking
        User_Data_t user_data;                        //This is the fw version and user extra word storage
        Vx725_Vx730_Board_Data_t vx725_vx730_board_data; //This is the board header data for the Vx725 and Vx730 boards
        Vx725_Vx730_PSD_Data_t vx725_vx730_psd_data;  //This is the PSD data for the Vx725 and Vx730 boards

        //Counters
        uint32_t EVTS=0;        //Total number of entries unpacked since last time sort
        uint64_t BYTES_READ=0;  //Total number of Bytes read since last time sort
        uint64_t TOTAL_BYTES=0; //Total number of Bytes read
        uint32_t progresscounter=1; //Keep track of how many progress statements have been made
        int gzret=1;            //number of bytes read by gzread

        //Some CAEN structures to optimize reads
        V1730_Header_t v1730_header;
        V1730_ChAgg_Header_t v1730_chagg_header;
        uint32_t v1730_chagg_data[Max_ChAgg_Size];

        //MIDAS Bank Stuff
        EventHeader_t head;     //MIDAS event header
        BankHeader_t bhead;     //MIDAS bank header
        Bank32_t bank32;        //MIDAS 32-bit bank
        Bank_t bank;            //MIDAS 16-bit bank

        uint32_t TotalDataSize=0; // head.fDataSize;
        uint32_t TotalBankSize=0; // bhead.fDataSize;
        uint32_t EventBankSize=0; // bank32fDataSize;

        //Scalers
        Sclr_Totals_t sclr_totals; //Scaler Totals
        Sclr_Rates_t sclr_rates; //Scaler Rates

        //time profiling for performance
        struct timeval tv; //Real time
        double time_elapsed; //Elapsed time
        double time_elapsed_old; //Previous elapsed time

        //Scaler Variables for caen2018 format
        struct timeval timevalue;    //Time at which scalers were recorded
        uint32_t Digitizer_Rates[20]; //Digitizer read rates in bytes per second
        uint16_t ADC_Temp[20][16];   //0x1nA8 ADC Temps in degrees C
        uint32_t Channel_Status[20][16]; //0x1n88 Channel status registers
        uint32_t Acquisition_Status[20]; //0x8104 Acquisition Status
        uint32_t Failure_Status[20]; //0x8178 Board Failure Status
        uint32_t Readout_Status[20]; //0xEF04 Readout Status
        uint32_t Register_0x8504n[20][8]; //0x8500 + 4n (Tells how many buffers are left to readout in each pair)
        uint32_t Register_0x1n2C[20][16]; //0x1n2C

        //channel vector
        vector<int> channels;

        double scaler_timestamp = -998.;
        double Qbeam = -998.;
        double t0s = -998.;
        double clic = -998.;

        //Start of the unpacking process
        gettimeofday(&tv,NULL);
        double unpack_begin = tv.tv_sec+(tv.tv_usec/1000000.0);

        DANCE_Info("Unpacker","Started Unpacking");

        //Stage 0 unpacking
        if(input_params.Read_Binary==0 && input_params.Read_Simulation==0) {
                stringstream umsg; umsg.str(""); umsg<<"Data Format: "<<input_params.DataFormat;
                DANCE_Info("Unpacker",umsg.str());

                while(run) {
                        if(analysis_params->entries_unpacked > EventLimit) {
                                run=false;
                        }

                        //Progess indicator
                        if(analysis_params->entries_unpacked > progresscounter*ProgressInterval) {
                                progresscounter++;
                                cout<<"Processing Run Number: "<<input_params.RunNumber<<endl;
                                if(datadeque.size()>0) {
                                        cout<<"Oldest Time in the Buffer: "<<datadeque[0].TOF<<endl;
                                        cout<<"Newest Time in the Buffer: "<<datadeque[datadeque.size()-1].TOF<<endl;
                                }

                                cout<<analysis_params->entries_unpacked<<" Entries Unpacked "<<endl;
                                cout<<analysis_params->entries_awaiting_timesort<<" Entries Awaiting timesort"<<endl;
                                cout<<datadeque.size()<<" Entries Sorted and in the Buffer"<<endl;

                                gettimeofday(&tv,NULL);
                                time_elapsed=tv.tv_sec+(tv.tv_usec/1000000.0);

                                cout << "Average Entry Processing Rate: "<<(double)analysis_params->entries_unpacked/(time_elapsed-unpack_begin)<<" Entries per second "<<endl;
                                cout << "Average Data Read Rate: "<<(double)TOTAL_BYTES/(time_elapsed-unpack_begin)/1024./1024.<<" MB/s"<<endl;
                                cout << "Instantaneous Data Read Rate: "<<(double)BYTES_READ/(time_elapsed-time_elapsed_old)/1024./1024.<<" MB/s"<<endl;
                                cout << (double)TOTAL_BYTES/1024./1024./1024.<<" GiB Read"<<endl<<endl<<endl;

                                BYTES_READ=0;
                                time_elapsed_old = time_elapsed;
                        }

                        if(strcmp(input_params.DataFormat.c_str(),"caen2018") == 0) {

                                //variables
                                bool readextra = false;

                                //counters
                                uint32_t dataword =0;
                                uint32_t BytesRead =0;
                                uint32_t wordstoread = 0;
                                uint32_t chaggcounter = 0;
                                uint32_t chaggwordstoread = 0;

                                //Start reading the file
                                gzret=gzread(gz_in,&head,sizeof(EventHeader_t));

                                if(gzret!=0) {

                                        TotalDataSize=head.fDataSize;

                                        BYTES_READ += head.fDataSize;
                                        TOTAL_BYTES += head.fDataSize;

                                        if(head.fEventId==1) { // DATA

                                                TotalBankSize=0;
                                                EventBankSize=0;

                                                gzret=gzread(gz_in,&bhead,sizeof(BankHeader_t));
                                                TotalBankSize = bhead.fDataSize;

                                                while(TotalBankSize>0) {

                                                        gzret=gzread(gz_in,&bank32,sizeof(Bank32_t));
                                                        TotalBankSize -= sizeof(Bank32_t);

                                                        EventBankSize = bank32.fDataSize;

                                                        //the data lie on 8 byte boundaries so there will be an extra 4 bytes at the end of the data that is "unaccounted" for in the header
                                                        readextra = false;
                                                        if(EventBankSize%8 !=0) {
                                                                readextra = true;
                                                        }

                                                        //Read the firmware version and board ID
                                                        gzret=gzread(gz_in,&dataword,sizeof(dataword));
                                                        TotalBankSize -= sizeof(dataword);
                                                        EventBankSize -=  sizeof(dataword);

                                                        user_data.fw_majrev = (dataword & MAJREV_MASK);
                                                        user_data.fw_minrev = (dataword & MINREV_MASK) >> 8;
                                                        user_data.modtype = (dataword & MODTYPE_MASK) >> 14;
                                                        user_data.modtype = 730;
                                                        user_data.boardid = (dataword & BOARDID_MASK) >> 26;

                                                        //Read the user extras word
                                                        gzret=gzread(gz_in,&dataword,sizeof(dataword));
                                                        TotalBankSize -= sizeof(dataword);
                                                        EventBankSize -=  sizeof(dataword);

                                                        user_data.user_extra = dataword;

                                                        while(EventBankSize>0) {

                                                                BytesRead =0;

                                                                //Make sure its a Vx725 or Vx730
                                                                if(user_data.modtype == 725 || user_data.modtype == 730) {

                                                                        //Read in the Vx725_Vx730 header
                                                                        gzret=gzread(gz_in,&v1730_header,sizeof(v1730_header));
                                                                        BytesRead += gzret;

                                                                        //Unpack the header information
                                                                        func_ret = unpack_vx725_vx730_board_data(&v1730_header, &vx725_vx730_board_data);


                                                                        //Make sure the board header ID is 10 before proceeding
                                                                        if(vx725_vx730_board_data.header != 10) {
                                                                                umsg.str(""); umsg<<"CAEN Data Header is NOT 10! \nEntries: "<<EVTS<<" Total Entries: "<<analysis_params->entries_unpacked<<" \nData beyond this point would be corrupt. Exiting analysis!";
                                                                                DANCE_Error("Unpacker",umsg.str());
                                                                                run = false;
                                                                                return -1;
                                                                                break;
                                                                        }

                                                                        //interpret the channel mask
                                                                        channels.clear();
                                                                        for(int m=0; m<8; m++) {
                                                                                if((( vx725_vx730_board_data.channelmask >> m) & 0x1)) {
                                                                                        channels.push_back(2*m);
                                                                                }
                                                                        }

                                                                        //Number of words left in the CAEN data
                                                                        wordstoread = vx725_vx730_board_data.boardaggsize-4;

                                                                        //Number of channel aggregates unpacked
                                                                        chaggcounter = 0;

                                                                        while (wordstoread>0) {

                                                                                //Read the Vx725_Vx730 channel aggregate header
                                                                                gzret=gzread(gz_in,&v1730_chagg_header,sizeof(v1730_chagg_header));
                                                                                BytesRead += gzret;
                                                                                wordstoread -= 2;

                                                                                // PSD
                                                                                if(user_data.fw_majrev == 136) {
                                                                                        func_ret = unpack_vx725_vx730_psd_chagg_header(&v1730_chagg_header, &vx725_vx730_psd_data);

                                                                                        //Number of words in the channel aggregate left to read
                                                                                        chaggwordstoread = vx725_vx730_psd_data.chagg_size - 2;

                                                                                        //Unpack the channel aggreate
                                                                                        while (chaggwordstoread>0) {

                                                                                                //Read the Vx725_Vx730 PSD channel aggregate
                                                                                                gzret=gzread(gz_in,&v1730_chagg_data,vx725_vx730_psd_data.individual_chagg_size*sizeof(uint32_t));
                                                                                                BytesRead += gzret;
                                                                                                wordstoread -= vx725_vx730_psd_data.individual_chagg_size;
                                                                                                chaggwordstoread -= vx725_vx730_psd_data.individual_chagg_size;

                                                                                                //unpack the channel agregate
                                                                                                func_ret = unpack_vx725_vx730_psd_chagg(v1730_chagg_data, &vx725_vx730_psd_data);

                                                                                                //Set the remaining analysis variables
                                                                                                db_arr[EVTS].Valid = 1; //Everything starts valid
                                                                                                db_arr[EVTS].board = user_data.boardid; //Board ID
                                                                                                db_arr[EVTS].channel = vx725_vx730_psd_data.channel + channels[chaggcounter]; //Channel ID
                                                                                                db_arr[EVTS].Ifast = vx725_vx730_psd_data.qshort;//Fast Integral
                                                                                                db_arr[EVTS].Islow = vx725_vx730_psd_data.qlong;//DICER:Slow Integral = long integral
                                                                                                db_arr[EVTS].InvalidReason = 0;

                                                                                                //Map it
                                                                                                db_arr[EVTS].ID = MapID[db_arr[EVTS].channel][db_arr[EVTS].board];

                                                                                                //Do waveform analysis and calculate times
                                                                                                if(vx725_vx730_psd_data.dual_trace) {
                                                                                                        db_arr[EVTS].Ns = 4.*vx725_vx730_psd_data.nsdb8; //Dual trace effectively reduces the sampling frequency
                                                                                                }
                                                                                                else {
                                                                                                        db_arr[EVTS].Ns = 8.*vx725_vx730_psd_data.nsdb8;
                                                                                                }

                                                                                                double dT=0.;
                                                                                                analysis_params->wf_integral=0.;

                                                                                                //If the detector is not a DANCE crystal or the use fine time is off
                                                                                                if ( !input_params.Use_Firmware_FineTime || db_arr[EVTS].ID >= 162) {
                                                                                                        dT = Calculate_Fractional_Time(vx725_vx730_psd_data.analog_probe1, //Function that calculates the fine time stamp
                                                                                                                                       db_arr[EVTS].Ns,
                                                                                                                                       vx725_vx730_psd_data.dual_trace,
                                                                                                                                       user_data.modtype,
                                                                                                                                       analysis_params);
                                                                                                }
                                                                                                else {
                                                                                                        dT = 2.* vx725_vx730_psd_data.fine_time_stamp/1024.;
                                                                                                }

                                                                                                //Set the timestamps
                                                                                                db_arr[EVTS].timestamp = vx725_vx730_psd_data.trigger_time_tag; //31-bit time in clock ticks
                                                                                                db_arr[EVTS].timestamp += 2147483648*vx725_vx730_psd_data.extended_time_stamp; //16-bit extended time in clock ticks
                                                                                                db_arr[EVTS].timestamp *= 2.; //timestamp now in ns
                                                                                                db_arr[EVTS].timestamp += dT; //Full timestamp in ns

                                                                                                if(analysis_params->wf_integral/(1.*db_arr[EVTS].Islow) < 0.05 || analysis_params->wf_integral/(1.*db_arr[EVTS].Islow) > 0.1 ) {
                                                                                                        db_arr[EVTS].pileup_detected=1; //Full timestamp in ns
                                                                                                }
                                                                                                else {
                                                                                                        db_arr[EVTS].pileup_detected=0; //Full timestamp in ns
                                                                                                }

                                                                                                db_arr[EVTS].TOF = db_arr[EVTS].timestamp; //TOF start as Full timestamp in ns

                                                                                                db_arr[EVTS].scaler_timestamp = scaler_timestamp;
                                                                                                db_arr[EVTS].t0s = t0s;
                                                                                                db_arr[EVTS].Qbeam = Qbeam;
                                                                                                db_arr[EVTS].clic = clic;
                                                                                                db_arr[EVTS].wfm = getWFM(vx725_vx730_psd_data.analog_probe1, db_arr[EVTS].Ns);

                                                                                                //keep track of the smallest timestamp
                                                                                                if(db_arr[EVTS].TOF<analysis_params->smallest_timestamp) {
                                                                                                        analysis_params->smallest_timestamp=db_arr[EVTS].TOF;
                                                                                                }
                                                                                                //keep track of the largest timestamp
                                                                                                if(db_arr[EVTS].TOF>analysis_params->largest_timestamp) {
                                                                                                        analysis_params->largest_timestamp=db_arr[EVTS].TOF;
                                                                                                }

                                                                                                EVTS++;

                                                                                                analysis_params->entries_unpacked++;
                                                                                                analysis_params->entries_awaiting_timesort++;
                                                                                        } //End of check on chagg words to read

                                                                                        //incriment the chagg counter
                                                                                        chaggcounter++;
                                                                                } //End of check on PSD
                                                                        } //End of wordstoread > 0

                                                                        EventBankSize -= BytesRead;
                                                                        TotalBankSize -= BytesRead;
                                                                } //End of check on 725 or 730
                                                        } //End of check on event bank size

                                                        if(readextra) {
                                                                uint32_t extra = 0;
                                                                gzret=gzread(gz_in,&extra,sizeof(extra));
                                                                TotalBankSize -= sizeof(extra);
                                                        } //End of read extra
                                                } //End of check  on total bank size
                                        } //Endf of EventID 1 (Data)
                                        else if(head.fEventId==2) { // SCALER

                                                TotalBankSize  = head.fDataSize;

                                                gzread(gz_in,&bhead,sizeof(BankHeader_t));
                                                TotalBankSize -= sizeof( BankHeader_t );

                                                while (TotalBankSize > 0) {
                                                        //MLTM
                                                        gzread( gz_in, &bank32, sizeof( Bank32_t ) );
                                                        TotalBankSize -= sizeof( Bank32_t );
                                                        //see if data is on an 8-byte boundary
                                                        bool readextra = false;
                                                        if(bank32.fDataSize%8 !=0) {
                                                                readextra = true;
                                                        }

                                                        uint32_t time_seconds;

                                                        if (bank32.fName[0]=='M' && bank32.fName[1]=='L' && bank32.fName[2]== 'T' && bank32.fName[3]=='M') {

                                                                gzret=gzread(gz_in,&time_seconds,sizeof(time_seconds));
                                                                TotalBankSize-=sizeof(time_seconds);

                                                                if(time_start==0) {
                                                                        time_start=time_seconds;
                                                                        cout<<endl<<endl;
                                                                        cout<<"Set time_start="<<time_start<<" Note: scalers are read 1/min"<<endl;
                                                                        cout<<endl<<endl;
                                                                }
                                                        }
                                                        if (bank32.fName[0]=='S' && bank32.fName[1]=='C' && bank32.fName[2]== 'L' && bank32.fName[3]=='R') {

                                                                gzret=gzread(gz_in,&sclr_totals,sizeof(sclr_totals));
                                                                TotalBankSize-=sizeof(sclr_totals);

                                                                // scalers info
                                                                double timestamp = (time_seconds-time_start)*1.E-3;
                                                                Qbeam = sclr_totals.totals[1]-Beam_lastTOT;
                                                                t0s = sclr_totals.totals[2]-T0s_lastTOT;
                                                                clic = sclr_totals.totals[4]-CLIC_lastTOT;

                                                                scaler_timestamp = timestamp;
                                                                Beam_lastTOT = sclr_totals.totals[1];
                                                                T0s_lastTOT = sclr_totals.totals[2];
                                                                CLIC_lastTOT = sclr_totals.totals[4];
                                                        }
                                                        if (bank32.fName[0]=='R' && bank32.fName[1]=='A' && bank32.fName[2]== 'T' && bank32.fName[3]=='E') {

                                                                gzret=gzread(gz_in,&sclr_rates,sizeof(sclr_rates));
                                                                TotalBankSize-=sizeof(sclr_rates);

                                                                // double timestamp = (time_seconds-time_start)*1.E-3;
                                                                // double rate_clic = sclr_rates.rates[1];
                                                                // double rate_Qbeam = sclr_rates.rates[4];
                                                        }

                                                        if(readextra) {
                                                                uint32_t extra = 0;
                                                                gzret=gzread(gz_in,&extra,sizeof(extra));
                                                                TotalBankSize -= sizeof(extra);
                                                        }

                                                } //End of while(TotalBankSize > 0)

                                        } // End of Event ID 2 (Scalers)
                                        else if(head.fEventId==8) { // DIAGNOSTIC

                                                gzret=gzread(gz_in,&bhead,sizeof(BankHeader_t));
                                                TotalBankSize = bhead.fDataSize;

                                                //This is the numbef of active boards
                                                int nactiveboards = 0;

                                                while(TotalBankSize > 0) {
                                                        gzret=gzread(gz_in,&bank,sizeof(BankHeader_t));
                                                        TotalBankSize-=sizeof(Bank_t);
                                                        //see if data is on an 8-byte boundary
                                                        bool readextra = false;
                                                        if(bank.fDataSize%8 !=0) {
                                                                readextra = true;
                                                        }

                                                        //This is the time struct
                                                        if (bank.fName[0]=='T' && bank.fName[1]=='I' && bank.fName[2]== 'M' && bank.fName[3]=='E') {
                                                                outputdiagnosticsfile << "TIME\n";
                                                                gzret=gzread(gz_in,&timevalue,sizeof(timevalue));
                                                                TotalBankSize-=sizeof(timevalue);

                                                                outputdiagnosticsfile << timevalue.tv_sec<<"  "<<timevalue.tv_usec<<"\n";
                                                        }
                                                        //These are the Digitizer Rates
                                                        if (bank.fName[0]=='S' && bank.fName[1]=='C' && bank.fName[2]== 'L' && bank.fName[3]=='R') {
                                                                nactiveboards = bank.fDataSize/sizeof(uint32_t);
                                                                outputdiagnosticsfile << "SCLR  "<<nactiveboards<<"\n";
                                                                for(int i=0; i<nactiveboards; i++) {
                                                                        gzret=gzread(gz_in,&Digitizer_Rates[i],sizeof(uint32_t));
                                                                        TotalBankSize-=sizeof(uint32_t);
                                                                        outputdiagnosticsfile << Digitizer_Rates[i]<<"\n";
                                                                }
                                                        }

                                                        //These are the Acquisition Status
                                                        if (bank.fName[0]=='A' && bank.fName[1]=='C' && bank.fName[2]== 'Q' && bank.fName[3]=='S') {
                                                                nactiveboards = bank.fDataSize/sizeof(uint32_t);
                                                                outputdiagnosticsfile << "ACQS  "<<nactiveboards<<"\n";
                                                                for(int i=0; i<nactiveboards; i++) {
                                                                        gzret=gzread(gz_in,&Acquisition_Status[i],sizeof(uint32_t));
                                                                        TotalBankSize-=sizeof(uint32_t);
                                                                        outputdiagnosticsfile << Acquisition_Status[i]<<"\n";
                                                                }
                                                        }

                                                        //These are the Failure Status
                                                        if (bank.fName[0]=='F' && bank.fName[1]=='A' && bank.fName[2]== 'I' && bank.fName[3]=='L') {
                                                                nactiveboards = bank.fDataSize/sizeof(uint32_t);
                                                                outputdiagnosticsfile << "FAIL  "<<nactiveboards<<"\n";
                                                                for(int i=0; i<nactiveboards; i++) {
                                                                        gzret=gzread(gz_in,&Failure_Status[i],sizeof(uint32_t));

                                                                        if(Failure_Status[i] != 0) {
                                                                                faillog<<"Run: "<<input_params.RunNumber<<"  Board: "<<i<<" Failure_Status: "<<Failure_Status[i]<<endl;
                                                                        }
                                                                        TotalBankSize-=sizeof(uint32_t);
                                                                        outputdiagnosticsfile << Failure_Status[i]<<"\n";
                                                                }
                                                        }

                                                        //These are the Readout Status
                                                        if (bank.fName[0]=='R' && bank.fName[1]=='E' && bank.fName[2]== 'A' && bank.fName[3]=='D') {
                                                                nactiveboards = bank.fDataSize/sizeof(uint32_t);
                                                                outputdiagnosticsfile << "READ  "<<nactiveboards<<"\n";
                                                                for(int i=0; i<nactiveboards; i++) {
                                                                        gzret=gzread(gz_in,&Readout_Status[i],sizeof(uint32_t));
                                                                        TotalBankSize-=sizeof(uint32_t);
                                                                        outputdiagnosticsfile << Readout_Status[i]<<"\n";
                                                                }
                                                        }

                                                        //These are the 8500 + 4n register values
                                                        if (bank.fName[0]=='D' && bank.fName[1]=='I' && bank.fName[2]== 'A' && bank.fName[3]=='G') {
                                                                outputdiagnosticsfile << "DIAG  "<<nactiveboards<<"\n";

                                                                for(int i=0; i<nactiveboards; i++) {
                                                                        for(int i=0; i<8; i++) {
                                                                                gzret=gzread(gz_in,&Register_0x8504n[i][i],sizeof(uint32_t));
                                                                                TotalBankSize-=sizeof(uint32_t);
                                                                                outputdiagnosticsfile << Register_0x8504n[i][i]<<"  ";
                                                                        }
                                                                        outputdiagnosticsfile <<"\n";

                                                                }
                                                        }

                                                        //These are the ADC Temps
                                                        if (bank.fName[0]=='T' && bank.fName[1]=='E' && bank.fName[2]== 'M' && bank.fName[3]=='P') {
                                                                outputdiagnosticsfile << "TEMP  "<<nactiveboards<<"\n";
                                                                for(int i=0; i<nactiveboards; i++) {
                                                                        for(int i=0; i<8; i++) {
                                                                                gzret=gzread(gz_in,&ADC_Temp[i][i],sizeof(uint16_t));
                                                                                TotalBankSize-=sizeof(uint16_t);
                                                                                outputdiagnosticsfile << ADC_Temp[i][i]<<"  ";
                                                                        }
                                                                        outputdiagnosticsfile <<"\n";
                                                                }
                                                        }

                                                        //These are the 0x1n2C values
                                                        if (bank.fName[0]=='1' && bank.fName[1]=='n' && bank.fName[2]== '2' && bank.fName[3]=='C') {
                                                                outputdiagnosticsfile << "1n2C  "<<nactiveboards<<"\n";
                                                                for(int i=0; i<nactiveboards; i++) {
                                                                        for(int i=0; i<8; i++) {
                                                                                gzret=gzread(gz_in,&Register_0x1n2C[i][i],sizeof(uint32_t));
                                                                                TotalBankSize-=sizeof(uint32_t);
                                                                                outputdiagnosticsfile << Register_0x1n2C[i][i]<<"  ";
                                                                        }
                                                                        outputdiagnosticsfile <<"\n";
                                                                }
                                                        }

                                                        //These are the Channel Status
                                                        if (bank.fName[0]=='C' && bank.fName[1]=='H' && bank.fName[2]== 'S' && bank.fName[3]=='T') {
                                                                outputdiagnosticsfile << "CHST  "<<nactiveboards<<"\n";
                                                                for(int i=0; i<nactiveboards; i++) {
                                                                        for(int i=0; i<8; i++) {
                                                                                gzret=gzread(gz_in,&Channel_Status[i][i],sizeof(uint32_t));
                                                                                TotalBankSize-=sizeof(uint32_t);
                                                                                outputdiagnosticsfile << Channel_Status[i][i]<<"  ";
                                                                        }
                                                                        outputdiagnosticsfile <<"\n";
                                                                }
                                                        }

                                                        if(readextra) {
                                                                uint32_t extra = 0;
                                                                gzret=gzread(gz_in,&extra,sizeof(extra));
                                                                TotalBankSize -= sizeof(extra);
                                                        }
                                                }
                                        } //End of Event ID 8 (Diagnostics)
                                        else if(head.fEventId==10) { // PADDLE

                                                gzret=gzread(gz_in,&bhead,sizeof(BankHeader_t));
                                                TotalBankSize = bhead.fDataSize;

                                                while(TotalBankSize > 0) {

                                                        gzret=gzread(gz_in,&bank,sizeof(BankHeader_t));
                                                        TotalBankSize-=sizeof(Bank_t);

                                                        //see if data is on an 8-byte boundary
                                                        bool readextra = false;
                                                        if(bank.fDataSize%8 !=0) {
                                                                readextra = true;
                                                        }

                                                        //This is the time struct
                                                        if (bank.fName[0]=='T' && bank.fName[1]=='I' && bank.fName[2]== 'M' && bank.fName[3]=='E') {
                                                                gzret=gzread(gz_in,&timevalue,sizeof(timevalue));
                                                                TotalBankSize-=sizeof(timevalue);
                                                        }

                                                        uint32_t config, request, status;

                                                        //These are the Digitizer Rates
                                                        if (bank.fName[0]=='P' && bank.fName[1]=='A' && bank.fName[2]== 'D' && bank.fName[3]=='L') {
                                                                gzret=gzread(gz_in,&config,sizeof(config));
                                                                TotalBankSize-=sizeof(config);
                                                                gzret=gzread(gz_in,&request,sizeof(request));
                                                                TotalBankSize-=sizeof(request);
                                                                gzret=gzread(gz_in,&status,sizeof(status));
                                                                TotalBankSize-=sizeof(status);
                                                        }

                                                        if(readextra) {
                                                                uint32_t extra = 0;
                                                                gzret=gzread(gz_in,&extra,sizeof(extra));
                                                                TotalBankSize -= sizeof(extra);
                                                        }
                                                } //End of while(TotalBankSize > 0)
                                        } // End of Event ID 10 (Paddle event)
                                        else if(head.fEventId==0x8000 || head.fEventId==0x8001 || head.fEventId==0x8002 || head.fEventId == 9 ) { // OTHER: 0x8000 is a begin of run, 0x8001 is an end of run, and 0x8002 is an ASCII message created by the logger

                                                if(head.fEventId==0x8001) {
                                                        run=false;
                                                        break;
                                                }

                                                char *fData;
                                                fData=(char*)malloc(head.fDataSize);
                                                gzret=gzread(gz_in,fData,head.fDataSize);
                                                free (fData);
                                        } // End of Event ID XXX (Other event)
                                        else { // GARBAGE

                                                TotalBankSize=TotalDataSize;

                                                uint32_t garbage;
                                                while(TotalBankSize > 0) {
                                                        gzret = gzread(gz_in,&garbage, sizeof(garbage));
                                                        TotalBankSize -= sizeof(garbage);
                                                }
                                        } //End of else (Garbage)
                                } //End of EventHeader gzret > 0
                        } //End of caen2018 format check
                        else {
                                umsg.str(""); umsg<<"Unrecognized Data Format "<<input_params.DataFormat;
                                DANCE_Error("Unpacker",umsg.str());
                                return -1;
                        }

                        if(EVTS >= BlockBufferSize/2) {
                                umsg.str(""); umsg<<"There are "<<EVTS<<" Entries left to sort and "<<datadeque.size()<<" Entries left in the Buffer\n\n";
                                DANCE_Info("Unpacker",umsg.str());

                                //Sort this block of data
                                func_ret = sort_array(db_arr,datadeque,EVTS,input_params,analysis_params);
                                if(func_ret) {
                                        DANCE_Error("Unpacker","Problem with sort_array in the MIDAS Reader");
                                        return -1;
                                }

                                //Eventbuild
                                func_ret = Build_Events(datadeque,input_params,analysis_params);
                                if(func_ret) {
                                        DANCE_Error("Unpacker","Problem with build_events in the MIDAS Reader");
                                        return -1;
                                }

                                EVTS=0;
                                analysis_params->entries_awaiting_timesort=0;
                                analysis_params->smallest_timestamp=2.814749767E+14;
                        } //end check on block buffer size and eventbuild
                }    //end of while run

                umsg.str(""); umsg<<"Run Length: "<<analysis_params->largest_timestamp/1.E+9<<" seconds";
                DANCE_Info("Unpacker",umsg.str());
                umsg.str(""); umsg<<"Finished Unpacking Data";
                DANCE_Success("Unpacker",umsg.str());

                //see if anything is left in the unsorted part
                if(EVTS>0) {

                        umsg.str(""); umsg<<"There are "<<EVTS<<" Entries left to sort and "<<datadeque.size()<<" Entries left in the Buffer\n\n";
                        DANCE_Info("Unpacker",umsg.str());


                        //Sort this block of data
                        func_ret = sort_array(db_arr,datadeque,EVTS,input_params,analysis_params);
                        if(func_ret) {
                                DANCE_Error("Unpacker","Problem with sort_array in the empty stage of the MIDAS Reader");
                                return -1;
                        }
                        umsg.str(""); umsg<<"Sort "<<EVTS<<" events and func_ret="<<func_ret;
                        DANCE_Success("Unpacker",umsg.str());

                        EVTS=0;
                        analysis_params->entries_awaiting_timesort=0;
                }

                if(datadeque.size()>0) {

                        //need to set the buffer depth to zero
                        input_params.Buffer_Depth = 0;

                        //Eventbuild
                        func_ret = Build_Events(datadeque,input_params,analysis_params);
                        if(func_ret) {
                                DANCE_Error("Unpacker","Problem with build_events in the empty stage of the MIDAS Reader");
                                return -1;
                        }

                        if(datadeque.size()==0) {
                                umsg.str(""); umsg<<"Buffer empty, unpacking complete.";
                                DANCE_Success("Unpacker",umsg.str());
                        }
                }   //end check on timesort and datadeque
        } // END OF MIDAS READER

        //oputput the rootfile
        //Name of the output root file
        stringstream rootfilename; rootfilename.str();
        rootfilename << "./stage0_root/S0Run_";
        rootfilename << input_params.RunNumber;

        //make the root file
        TFile *fout;
        //Make the file
        fout = new TFile(Form("%s_%dns_CW_%dns_CBT_%dns_DEBT.root",rootfilename.str().c_str(),
                              (int)input_params.Coincidence_Window,
                              (int)input_params.Crystal_Blocking_Time,
                              (int)input_params.DEvent_Blocking_Time),"RECREATE");
        DANCE_Success("Unpacker","Rootfile Created");

        Write_Analyzer_Histograms(fout, input_params);
        fout->Write();
        DANCE_Success("Unpacker","Rootfile Written");

        delete[] db_arr;

        //Unpacking is finished.  Return the total number of events unpacked and analyzed
        return analysis_params->entries_unpacked;
}

int Initialize_Unpacker(Input_Parameters input_params) {

        DANCE_Init("Unpacker","Initializing");

        int func_ret = 0;

        cout<<"Buffer Depth: "<<input_params.Buffer_Depth<<" seconds"<<endl;
        cout<<"Coincidence Window: "<<input_params.Coincidence_Window<<" ns"<<endl;
        cout<<"Crystal Blocking Time: "<<input_params.Crystal_Blocking_Time<<" ns"<<endl;
        cout<<"DANCE Event Blocking Time: "<<input_params.DEvent_Blocking_Time<<" ns"<<endl;

        if(input_params.HAVE_Threshold) {
                cout<<"Energy Thresholds are ON and set to: "<<input_params.Energy_Threshold<<" MeV"<<endl;
        }
        else {
                cout<<"Energy Thresholds are OFF"<<endl;
        }
        cout<<endl;

        //initialize histograms
        func_ret += Create_Unpacker_Histograms(input_params);

        //initialize DANCE Map
        func_ret +=  Make_DANCE_Map();

        if(func_ret==0) {
                DANCE_Success("Unpacker","Initialized");
        }
        else {
                DANCE_Error("Unpacker","Initilization Failed. Exiting!");
        }

        return func_ret;
}

