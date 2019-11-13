//***************************//
//*  Christopher J. Prokop  *//
//*  cprokop@lanl.gov       *//
//*  global.h               *// 
//*  Last Edit: 04/19/19    *//  
//***************************//

#ifndef GLOBAL_H
#define GLOBAL_H

#include <iostream>
#include <string>

//Status indicators
#define EventLimit 4294967295  //Event limit to shut off the unpacker (2^32 -1)
#define ProgressInterval 200000   //Progress bar increments

//Some Global Unpacker Variables (DONT CHANGE UNLESS NEEDED)
#define BlockBufferSize 250000 //size of the block buffer (this has implications for unpacking speed. Too many sorts and there will be too much overhead. Not enough and NlogN is too big. N*log(N) vs k*n*log(n) where k*n=N)
//size of the DEVT array in the unpacker
#define MaxDEVTArrSize 300000  //this should be a number bigger than the block buffer size but too much bigger or else the RAM load will be high. Enable CheckBufferDepth to see how it is behaving
//Number of Channel aggregates that can be in one channel aggregate unpack
#define Max_ChAgg_Size 65535  //This is the maximum number of words the channel aggregate can be for the read to work properly
#define Max_Gamma_Removed 12 //This is how far to make the gamma removed spectra

//File Inputs
#define TMatrixFile "./Config/TMatrix.txt" 
#define	DanceMapFile "./Config/DanceMap.txt" 
#define DMatrixFile "./Config/DetectorMatrix.txt"

//File Input/Output
#define STAGE0_ROOT "./stage0_root"
#define DIAGNOSTICS "./diagnostics"
#define TIMEDEV_DIR "."
//#define TIMEDEV_DIR "../TimeDeviations"
#define CALIB_DIR "."
//#define CALIB_DIR "../Calibrations"

//IDs
#define T0_ID 200

#endif
