//*****************************//
//*  Christopher J. Prokop    *//
//*  cprokop@lanl.gov         *//
//*  eventbuilder.cpp         *//
//*  modified for DICER by ju *//
//*  Last Edit: 09/29/19      *//
//*****************************//

// FUnctions in this file
//     Initialize_Eventbuilder
//     Build_Events
//     Read_Moderation_Time
//     Create_Eventbuilder_Histograms
//     Write_Event_Builder_Histograms
// Other functions needed
//     Check_ULD
//     Check_Threshold
//     Check_Retrigger
//     Check_Alpha
//     Check_Gamma
//     Analyze_Data

//File includes
#include "global.h"
#include "analyzer.h"
#include "eventbuilder.h"

using namespace std;

stringstream emsg;

std::vector<DEVT_BANK> DANCE_eventvector;   //Vector to store dance events for analysis
std::vector<DEVT_BANK> BM_eventvector;      //Vector to store beam monitor events for analysis
std::vector<DEVT_BANK> T0_eventvector;      //Vector to store T0 monitor events for analysis

int Initialize_Eventbuilder(Input_Parameters input_params) {

        DANCE_Init("Eventbuilder","Initializing");

        int func_ret=0;

        //Make histograms
        func_ret = Create_Eventbuilder_Histograms(input_params);

        //Moderator Function
        //func_ret = Read_Moderation_Time_Graphs();

        //clear the event vectors
        DANCE_eventvector.clear();
        BM_eventvector.clear();
        T0_eventvector.clear();

        if(func_ret==0) {
                DANCE_Success("Eventbuilder", "Initizialized");
        }
        else {
                DANCE_Error("Eventbuilder","Initialization Failed. Exiting!");
        }
        return func_ret;
}

int Build_Events(deque<DEVT_BANK> &datadeque, Input_Parameters input_params, Analysis_Parameters *analysis_params) {

        //Eventbuild
        while(true) {

                //check to see if the buffer is longer than the length specificed in global.h
                if((datadeque[datadeque.size()-1].timestamp - datadeque[0].timestamp) >= (double)1.E+9*input_params.Buffer_Depth) {

                        analysis_params->entries_processed++;

                        //we have started to build
                        analysis_params->event_building_active=true;

                        double timestamp_t0 = analysis_params->last_timestamp[T0_ID];
                        datadeque[0].TOF = datadeque[0].timestamp - timestamp_t0;

                        //Check on time between T0s to remove any "junk" T0s.
                        //Nominal is 20 Hz (50e6 ns) so if they are not at least 1e6 ns aopar then they are useless...
                        if(datadeque[0].ID == T0_ID) {
                                if(((datadeque[0].timestamp - analysis_params->last_timestamp[T0_ID]) < 1.E+6) && (analysis_params->last_timestamp[T0_ID])>0 ) {
                                        datadeque[0].Valid=0;
                                }
                        }

                        //Update analysis params
                        analysis_params->last_timestamp[datadeque[0].ID] = datadeque[0].timestamp;
                        analysis_params->last_Islow[datadeque[0].ID] = datadeque[0].Islow;
                        analysis_params->last_Eslow[datadeque[0].ID] = datadeque[0].Eslow;

                        if(datadeque[0].Valid != 1) {
                                analysis_params->entries_invalid++;
                                datadeque.pop_front(); //remove the first entry in the deque

                        }
                        else {
                                analysis_params->last_valid_timestamp[datadeque[0].ID] = datadeque[0].timestamp;
                                analysis_params->last_valid_Islow[datadeque[0].ID] = datadeque[0].Islow;
                                analysis_params->last_valid_Eslow[datadeque[0].ID] = datadeque[0].Eslow;

                                if(datadeque[0].ID == 2 || datadeque[0].ID == 3) { // OREA detector coincidence

                                        if(DANCE_eventvector.size() == 0) {
                                                DANCE_eventvector.push_back(datadeque[0]); //put the first event in the events vector
                                                datadeque.pop_front(); //remove the first entry in the deque
                                                analysis_params->entries_built++;
                                        }
                                        else{
                                                if(datadeque[0].timestamp < (DANCE_eventvector[0].timestamp + input_params.Coincidence_Window)) {
                                                        DANCE_eventvector.push_back(datadeque[0]); //put the first event in the events vector
                                                        datadeque.pop_front(); //remove the first entry in the deque
                                                        analysis_params->entries_built++;
                                                }
                                                else {
                                                        Analyze_Data(DANCE_eventvector, input_params, analysis_params);

                                                        //Clear
                                                        DANCE_eventvector.clear();

                                                        //Put the entry at the start of the vector for next time through the loop
                                                        DANCE_eventvector.push_back(datadeque[0]); //put the first event in the events vector
                                                        datadeque.pop_front(); //remove the first entry in the deque
                                                        analysis_params->events_built++;
                                                        analysis_params->entries_built++;
                                                }
                                        } //End of check on DANCE_eventvector.size
                                } // if(datadeque[0].ID == 2 || datadeque[0].ID == 3) {
                                else if(datadeque[0].ID == T0_ID) { // T0
                                        T0_eventvector.push_back(datadeque[0]); //put the first event in the events vector
                                        datadeque.pop_front(); //remove the first entry in the deque
                                        analysis_params->events_built++;
                                        analysis_params->entries_built++;

                                        //Send it to the analyzer
                                        Analyze_Data(T0_eventvector, input_params, analysis_params);

                                        //Clear
                                        T0_eventvector.clear();
                                } // end else if(datadeque[0].ID == T0_ID)
                                else {
                                        analysis_params->Unknown_entries++;
                                        datadeque.pop_front(); //remove the first entry in the deque
                                }
                        } //End of check on valid event

                        if(datadeque.size()==0) {
                                break;
                        }
                }
                else {
                        break;
                }
        }

        return 0;
}

int Create_Eventbuilder_Histograms(Input_Parameters input_params) {

        DANCE_Info("Eventbuilder","Creating Histograms");

        DANCE_Success("Eventbuilder","Created Histograms");
        return 0;
}

int Write_Eventbuilder_Histograms(TFile *fout,Input_Parameters input_params, Analysis_Parameters *analysis_params) {

        DANCE_Info("Eventbuilder","Writing Histograms");

        fout->cd();

        DANCE_Success("Eventbuilder","Wrote Histograms");

        return 0;
}
