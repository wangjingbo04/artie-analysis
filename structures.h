//***************************//
//*  Christopher J. Prokop  *//
//*  cprokop@lanl.gov       *//
//*  structures.h           *//
//*  Last Edit: 11/06/18    *//
//***************************//

#ifndef STRUCTURES_H
#define STRUCTURES_H

//File includes
#include "global.h"
#include "message.h"

// C/C++ includes
#include <stdint.h>  //uint16_t, uint32_t, uint64_t
#include <string>
#include <vector>

/*size of the CEVT_BANK P Array*/
#define MaxHitsPerT0 500000

//Number of Scalers to read
#define N_SCLR 19

//MIDAS Event Structures

/// Event header
struct EventHeader_t {
        uint16_t fEventId; ///< event id
        uint16_t fTriggerMask; ///< event trigger mask
        uint32_t fSerialNumber; ///< event serial number
        uint32_t fTimeStamp; ///< event timestamp in seconds
        uint32_t fDataSize; ///< event size in bytes
};

/// Bank header
struct BankHeader_t {
        uint32_t fDataSize;
        uint32_t fFlags;
};

/// 16-bit data bank
struct Bank_t {
        char fName[4]; ///< bank name
        uint16_t fType; ///< type of data (see midas.h TID_xxx)
        uint16_t fDataSize;
};

/// 32-bit data bank
struct Bank32_t {
        char fName[4]; ///< bank name
        uint32_t fType; ///< type of data (see midas.h TID_xxx)
        uint32_t fDataSize;
};

struct Sclr_Totals_t {
        uint32_t totals[N_SCLR];
};

struct Sclr_Rates_t {
        uint32_t rates[N_SCLR];
};

/// Scalers
struct Sclr_t {
        uint32_t mmtm;
        char fName[4]; ///< bank name
        uint32_t fType; ///< type of data (see midas.h TID_xxx)
        uint32_t fDataSize;
        uint32_t scaler[24];
};


//User data masks
//FW VERSION WORD
#define MAJREV_MASK                         0x000000FF  //bits 0 to 7 inclusive
#define MINREV_MASK                         0x00003F00  //bits 8 to 13 inclusive
#define MODTYPE_MASK                        0x03FFC000  //bits 14 to 25 inclusive
#define BOARDID_MASK                        0xFC000000  //bits 26 to 31 inclusive

struct User_Data_t {
        //WORD 1
        uint8_t fw_majrev;
        uint8_t fw_minrev;
        uint16_t modtype;
        uint8_t boardid;
        //WORD 2
        uint32_t user_extra;
};

typedef struct {
        double timestamp;  // timestamp
        uint16_t Ns;         // number of samples in waveform
        uint16_t Ifast;      // short integral
        uint16_t Islow;      // long integral
        uint8_t board;       // board number
        uint8_t channel;     // channel number
        double TOF;          // Time of Flight in ns
        uint16_t ID;         // Extracted ID using DANCE Map
        uint8_t Valid;       // Valid Flag
        uint8_t InvalidReason; // Reason the entry is invalid
        int pileup_detected;  //Pileup detection from integral ratios

        // additional variables - ARTIE
        double scaler_timestamp;
        double t0s;
        double Qbeam;
        double clic;
        std::vector<uint16_t> wfm;

} DEVT_BANK;

//Input parameters
typedef struct {
        double Crystal_Blocking_Time;
        double DEvent_Blocking_Time;
        double Coincidence_Window;
        double Energy_Threshold; //MeV
        //Bools
        bool Read_Binary;
        bool Write_Binary;
        bool Read_Simulation;
        bool HAVE_Threshold;
        bool FitTimeDev;
        //Strings
        std::string DataFormat;
        std::string Simulation_File_Name;
        //QGated
        bool QGatedSpectra;
        int NQGates;
        double QGates[20]; //This gives 10 pairs
        //Isomers
        bool IsomerSpectra;
        int NIsomers;
        double IsomerPromptQGates[20]; //10 pairs
        int IsomerPromptMclGates[20]; //10 pairs
        double IsomerPromptTOFGates[20]; //10 pairs
        double IsomerDelayedQGates[20]; //10 pairs
        int IsomerDelayedMclGates[20]; //10 pairs
        double IsomerDelayedTOFGates[20]; //10 pairs
        bool JMOD_Background;
        int RunNumber;
        //Ways to evaluate efficiency from TOF
        bool Evaluate_DeadTime;
        double Artificial_TOF;
        std::string DetectorLoad_FileName;
        std::string DetectorLoad_HistName;
        int Long_Gate;
        bool Use_Firmware_FineTime;
        int Analysis_Stage;

        //Unpacker variables
        double Buffer_Depth;
} Input_Parameters;


//Analysis parameters
typedef struct {
        double last_timestamp[256];
        double last_Islow[256];
        double last_Eslow[256];

        double last_valid_timestamp[256];
        double last_valid_Islow[256];
        double last_valid_Eslow[256];

        uint32_t entries_unpacked;      //Entries that have been unpacked
        uint32_t entries_awaiting_timesort; //Entries in the devt array waiting for timesort
        uint32_t entries_written_to_binary; //Entries written to binary
        uint32_t entries_processed;     //Entries that have been through eventbuilding (valid or invalid)
        uint32_t entries_invalid;       //Entries invalid before analysis
        uint32_t entries_built;         //Entries built into events
        uint32_t events_built;          //Events built

        uint32_t entries_analyzed;
        uint32_t DANCE_entries_analyzed;
        uint32_t T0_entries_analyzed;
        uint32_t He3_entries_analyzed;
        uint32_t Li6_entries_analyzed;
        uint32_t U235_entries_analyzed;
        uint32_t Bkg_entries_analyzed;
        uint32_t Unknown_entries;

        uint32_t events_analyzed;
        uint32_t DANCE_events_analyzed;
        uint32_t T0_events_analyzed;
        uint32_t He3_events_analyzed;
        uint32_t Li6_events_analyzed;
        uint32_t Bkg_events_analyzed;
        uint32_t U235_events_analyzed;

        double max_buffer_utilization;

        bool first_sort;
        bool event_building_active; //this says whether or not we are event building yet
        double smallest_timestamp;
        double largest_timestamp;
        double wf_integral;
} Analysis_Parameters;

#endif
