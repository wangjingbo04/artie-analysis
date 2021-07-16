//***************************//
//*  Christopher J. Prokop  *//
//*  cprokop@lanl.gov       *//
//*  sort_functions.cpp     *//
//*  Last Edit: 11/06/18    *//
//***************************//

//File includes
#include "sort_functions.h"
#include "global.h"


// To heapify a subtree rooted with node i which is
// an index in arr[]. n is size of heap
void heapify(DEVT_BANK arr[], int n, int i) {
        int largest = i; // Initialize largest as root
        int l = 2*i + 1; // left = 2*i + 1
        int r = 2*i + 2; // right = 2*i + 2

        // If left child is larger than root
        if (l < n && arr[l].TOF > arr[largest].TOF)
                largest = l;

        // If right child is larger than largest so far
        if (r < n && arr[r].TOF > arr[largest].TOF)
                largest = r;

        // If largest is not root
        if (largest != i) {
                std::swap(arr[i], arr[largest]);

                // Recursively heapify the affected sub-tree
                heapify(arr, n, largest);
        }
}

// main function to do heap sort
void heapSort(DEVT_BANK arr[], int n) {
        // Build heap (rearrange array)
        for (int i = n / 2 - 1; i >= 0; i--)
                heapify(arr, n, i);

        // One by one extract an element from heap
        for (int i=n-1; i>=0; i--) {
                // Move current root to end
                std::swap(arr[0], arr[i]);

                // call max heapify on the reduced heap
                heapify(arr, i, 0);
        }
}


int sort_array(DEVT_BANK db_arr[], deque<DEVT_BANK> &datadeque, uint32_t EVTS, Input_Parameters input_params, Analysis_Parameters *analysis_params) {

        int EVT_SORT=EVTS;
        int deque_size=datadeque.size();

        //the first time through we want to sort and push everything from the first "block" onto the buffer
        if(!analysis_params->first_sort) {

                //check to see if there are any timestamps that originate before the first one in the buffer.  If so event building is broken and the analysis is wrong
                if(analysis_params->event_building_active) {
                        if(analysis_params->smallest_timestamp < datadeque[0].TOF) {
                                return -1;
                        }
                }

                //location where the smallest timestamp sits in the sorted data
                int first_index=0;

                //find where the smallest time stamp sits in the already time sorted data
                for(int k=datadeque.size()-1; k>=0; k--) {
                        if(analysis_params->smallest_timestamp >= datadeque[k].TOF) {
                                first_index=k-1;
                                break;
                        }
                }

                //place everything after that onto the unsorted array
                for(uint k=first_index; k<datadeque.size(); k++) {
                        db_arr[EVT_SORT]=datadeque[k];
                        EVT_SORT++;
                        if(EVT_SORT > MaxDEVTArrSize) {
                                DANCE_Error("Unpacker","Size of the buffer has exceeded MAXDEVTArrSize.  Change MAXDEVTArrSiz to a higher value");
                                return -1;
                        }
                        else {
                                double temp = (1.0*EVTS/(1.0*MaxDEVTArrSize));
                                if(temp>analysis_params->max_buffer_utilization) {
                                        analysis_params->max_buffer_utilization = temp;
                                }
                        }
                }

                //remove the ones put onto the array so we dont double things
                for(int k=0; k<(deque_size-first_index); k++) {
                        datadeque.pop_back();
                }
        }

        //the first sort is over
        analysis_params->first_sort=false;

        //sort the unsorted data
        heapSort(db_arr, EVT_SORT);

        //push the now sorted data onto the sorted buffer
        for(int j=0; j<EVT_SORT; j++) {
                //Update and push it onto the deque if valid
                datadeque.push_back(db_arr[j]);
        }

        return 0;
}


