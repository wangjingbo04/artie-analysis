//***************************//
//*  Jingbo Wang            *//
//*  jiowang@ucdavis.edu    *//
//*  README.md              *// 
//*  Last Edit: 11/08/19    *//  
//***************************//

ARTIE data analysis

--Unpacking raw data--

Take a look into the script UnpackerAnalysis.sh

Set PATHTODATA to piont the raw data directory.

Define the range of data number to be unpacked. 

To run the unpacker, do:

> ./UnpackerAnalysis

For more information about the unpacker, see the file README-unpacker



1. --Unpacked data files--

The diagnostic root files are stored in stage0_root and stage1_root.
The unpacking of raw data is done in stage0, and futher analysis is
done in stage1. 

We added a root tree into the stage0 root files, so the required information
can be read by ROOT macros from stage0 files. The idea is to have a indepent 
analysis stage using ROOT macros once the raw data is unpacked. Currently, the 
ROOT tree has included some basic branches. We will add more information as required
by the analysis. 

In priciple, stage1 will not be needed any more. We will write our own analysis
code and move the functionalities from stage1 analyzer to our own ROOT macros.

2. --ROOT-macro-based analysis framework--

I wrote a simple framework for data analysis. The idea is to avoid having everything
inside a single ROOT macro, and work can be parallized. 

The analysis macros are in /macro: 

(1) MainAnalysis.C 

This is the main analysis macro. All the tools are created and executed in this macro. 
Currently, the ROOT tree loop is written in other macros, but the histogram-based
analysis is still inside MainAnalysis.C. We will move all the detailed analysis code to
seperate macros. 

(2) ArtieData.h and ArtieData.C 

They are files created by ROOT MakeClass() function. 
It is an interface class which reads the artie tree from the ROOT files. I modified
the automatically generated class to add the TChain feature. TChain allows us to 
combine the same tree from different ROOT files. 

(3) ObjectManager.h and ObjectManager.C

This class can be considered as a collector of the TObjects (such as histograms and graphs) 
that are created from any location inside the framework. The ObjectManager pointer should
be passed to all the analyzer classes. Once an Object is created, it has to be pushed to 
ObjectManger where all objects are saved into an std::vector. ObjectManager will write all
the ROOT objects into a ROOT file, and is responsible to the delete of memory. 

All objects can be found by the name through FindObject(name)function. 

(4) ArgonAnalyzer.h and ArgonAnalyzer.C

This is an analysis class for the argon files (liquid and gas). 
It reads a tree from the root file, loops over the entries, and produce histograms or graphs 
for further analysis. 

The idea of this class is to make our analysis modular, so people can develop their own analysis
code indepently from each other. For example, if you want to analyze the carbon data, you will
need to create a new class with a similar name such as "CarbonAnalyzer.h (.C)". Inside this class, 
you can do whatever analysis you want through the loop over the tree entries. Just remember to push
the histograms into the ObjectManager for futher analysis. 

(5) ArtieStyle.h and ArtieStyle.C

This is a style class that defines the plot style. Examples can be found in my previous ARTIE talks. 


3. --Running analysis--

Define the files location in MainAnalysis.C and run command: 

> root MainAnalysis.C

The output file is ArtieObjects.root



===================================================================================================
Notes: please let me know if you have any question in running the data analysis within this framework. 








