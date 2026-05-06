#include <bayeux/dpp/chain_module.h>
#include <falaise/snemo/datamodels/calibrated_data.h>
#include <falaise/snemo/datamodels/particle_track_data.h>
#include <falaise/snemo/datamodels/precalibrated_data.h>
#include <falaise/snemo/datamodels/event_header.h>
#include <falaise/snemo/datamodels/tracker_trajectory_solution.h>
#include <falaise/snemo/datamodels/tracker_trajectory_data.h>
#include <falaise/snemo/datamodels/tracker_clustering_data.h>
#include <falaise/snemo/datamodels/tracker_cluster.h>
#include <bayeux/mctools/base_step_hit.h>
#include <bayeux/mctools/simulated_data.h>
#include "TFile.h"
#include "TTree.h"
#include <TH1D.h> 
#include <vector>
#include <string>
#include "TLatex.h"
#include "TVector3.h"
#include <set>
#include <TDirectory.h>
#include "TSystem.h"
#include <vector>
#include <cmath>
#include <iostream>
#include <sstream>
#include <fstream>
#include <iterator>
#include <cmath>
#include <random>
#include <TH1.h> 
#include <TH2D.h> 
#include <TH3D.h> 
#include <TGraph.h>
#include <vector>
#include <algorithm>
#include <cstddef>
#include <sqlite3.h>
#include "/sps/nemo/scratch/spratt/FalaiseSkeletonModules_maros_selection/Constants.hh"
#include <falaise/snemo/datamodels/unified_digitized_data.h>
#include "TObject.h"
#include "TMath.h"
#include <falaise/snemo/datamodels/geomid_utils.h>
#include <filesystem>
#include <iostream>
#include <vector>
#include <algorithm> // For std::sort
#include <cmath>     // For std::abs


const double CALO_ADC2MV = 2500./4096; // in mV/tick
const double CALO_SAMPLING_PERIOD_NS = 0.390625; // in ns
const double CALO_TDC2SEC = 6.25E-9; // in seconds
const double TRACKER_TDC2SEC = 12.5E-9; // in seconds
const double TRACKER_TDC2nSEC = 12.5; // in useconds
const double topbot_conv = 10E-6; // in ms


using namespace std;



class falaise_skeleton_module_ptd : public dpp::chain_module
{

public:
  // Constructor
  falaise_skeleton_module_ptd();

  // Destructor
  virtual ~falaise_skeleton_module_ptd();

  // Initialisation function
  virtual void initialize (const datatools::properties &,
                           datatools::service_manager &,
			   dpp::module_handle_dict_type &);

  struct TimeIndex {
    double time;
    size_t original_index;
};

  // Event processing function
  dpp::chain_module::process_status process (datatools::things & event);
  
private:
  int udd_event_counter;
  bool udd_calo_details;
  int  ptd_event_counter;
  int cellules_non_associated;
  bool ptd_details, has_an_electron_and_positron, has_SD_electron_and_positron, has_SD_two_electrons, opposite_side_e_gamma, same_side_elec, same_cluster_elec, has_a_same, ttd_details, sd_calo_details, sd_tracker_details;
  int event_number;
  int  cd_event_counter;
  bool cd_calo_details;
  bool cd_tracker_details;
  int64_t start_time_seconds;
  double_t start_time_ns;
  int64_t start_time_ps;
  
  
  int stop_time;
  int start_time;

  std::vector<int> bad_OM_numbers;

  TFile *save_file;
  int run_num;

  TFile *ee_int_root_file;
  TTree *ee_int_tree;
  int run_num_eeintroot;
  int event_num_eeintroot;
  int group_num_eeintroot;
  double_t event_time_eeintroot;
  std::vector<double> track_1_direction_eeintroot; // typically size 3
  std::vector<double> track_2_direction_eeintroot; // typically size 3
  double track_1_length_eeintroot;
  double track_2_length_eeintroot;
  std::vector<double> vertex_pos_eeintroot; // typically size 3
  int om1_num_eeintroot;
  int om2_num_eeintroot;
  double om_time_1_eeintroot;
  double om_time_2_eeintroot;
  double bb_en_eeintroot;
  double om1_en_eeintroot;
  double om2_en_eeintroot;


  TFile *ee_ext_root_file;
  TTree *ee_ext_tree;

  TFile *single_electron;
  TTree *single_electron_tree;

  std::vector<double_t> gamma_event_time;
  std::vector<double_t> neutron_bg_event_time;
  std::vector<int> neutron_bg_event_num;
  std::vector<int> cut_events_number;



  ////TRACKS PER EVENT
  ofstream log_file;
  TH1* tracks_per_event_hist;//
  TH1* tracks_per_event_with_partial_assoc_calo_hist;//
  TH1* tracks_per_event_with_all_assoc_calo_hist;//


    ////OM Hists
  std::vector<TH1D*> om_bb_spec_hists;

  //3 TRACK EVENT PLOTS

  TH1* energy_three_track_events;
  TH1* combined_gamma_tag_energy_3_track;
  TH1* combined_gamma_tag_energy_3_track_and_gamma_tags;
  TH1* energy_three_track_pp_events;
  TH1* combined_gamma_tag_energy_3_track_pp;
  TH1* combined_gamma_tag_energy_3_track_pp_and_gamma_tags;


  TH1* event_rate_hist;

  //4 TRACK EVENT PLOTS
  TH1* energy_four_track_events;
  TH1* energy_four_track_gamma_tag1;
  TH1* energy_four_track_pp_events;
  TH1* energy_four_track_pp_gamma_tag1;

  //1 Track Events
  TH1* energy_one_track_events_no_gamma;
  TH1* energy_one_track_events;
  TH1* energy_gamma_one_track_events_full;
  TH1* energy_gamma_one_track_events_split;
  TH1* energy_gamma_one_track_events_1_gamma;

  /////PEXT/PINT HISTOGRAMS
  TH1* Pext_hist;
  TH1* Pint_hist;
  TH2D* Pint_Pext_hist;//
  TH2D* Pint_deltat_hist;//
  TH2D* Pext_deltat_hist;//
  TH2D* internal_external_basic_plots;//
  TH2D* track_length_vs_delta_t;//
  TH2D* beta_vs_delta_t;//
  TH2D* tof_vs_delta_t;//
  TH1* delta_text_hist;//
  TH1* delta_tint_hist;//
  TH2D* delta_the_exp_ext;//
  TH2D* delta_the_exp_int;//
  TH2D* bb_pext_hist;

  ////VERTEX HIST
  TH1* vertex_distance_hist;

  ////2D/3D CUTS
  TH2D* bb_energy_time_2D_vertex_cut;
  TH3D* bb_energy_PEXT_PINT_3D_vertex_cut;


  //General Energy Plots
  TH1* all_calo_hits_energy;
  TH1* all_calo_hits_average_energy_per_event;

  //Timing Relation Plots
  TH1* time_difference_between_gamma_and_capture;
  TH1* time_difference_between_gamma_and_capture_lin;
  TH1* time_difference_between_gamma_and_any;
  TH1* time_difference_between_gamma_and_any_lin;
  TH1* bb_energy_vertex_ext_after_gamma_cut;

  ////BB ENERGY HISTS
  TH1* bb_energy;
  TH1* bb_energy_vertex_cut;
  TH1* bb_energy_vertex_ext_cut;
  TH1* bb_energy_vertex_int_cut;
  TH1* bb_energy_vertex_gamma_tag_0_int_cut;
  TH1* bb_energy_vertex_gamma_tag_0_int_300mincalo_cut;
  TH1* bb_energy_vertex_gamma_tag_0_int_300mincalo_noptdcalos_cut;
  TH1* bb_energy_vertex_gamma_tag_1_int_cut;//
  TH1* bb_time_vertex_gamma_tag_0_cut;
  TH1* gamma_tag_vertex_gamma_tag_1_int_cut;
  TH1* gamma_tag_vertex_gamma_tag_1_int_epair_cut;//
  TH1* bb_energy_vertex_gamma_tag_1_int_epair_cut;//
  TH1* total_energy_vertex_gamma_tag_0_ext_cut;

  //BB SIDE DEPENDANT TOPOLOGY CUTS
  TH1* bb_energy_vertex_ext_fr_fr_cut;
  TH1* bb_energy_vertex_ext_fr_it_cut;
  TH1* bb_energy_vertex_ext_it_fr_cut;
  TH1* bb_energy_vertex_ext_it_it_cut;

  TH1* bb_energy_vertex_int_it_it_cut;
  TH1* bb_energy_vertex_int_fr_fr_cut;
  TH1* bb_energy_vertex_int_fr_it_cut;

  //Vertex plots
  TH2* bb_VERTEX_vertex_ext_cut;
  TH2* bb_VERTEX_vertex_int_gamma_tag_0_cut;
  TH2* bb_VERTEX_vertex_ext_fr_fr_cut;
  TH2* bb_VERTEX_vertex_ext_fr_it_cut;
  TH2* bb_VERTEX_vertex_ext_it_fr_cut;
  TH2* bb_VERTEX_vertex_ext_it_it_cut;
  //Calo Plots
  TH1* bb_calo_vertex_ext_cut;
  TH1* bb_calo_vertex_int_gamma_tag_0_cut;
  TH1* bb_calo_vertex_ext_fr_fr_cut;
  TH1* bb_calo_vertex_ext_fr_it_cut;
  TH1* bb_calo_vertex_ext_it_fr_cut;
  TH1* bb_calo_vertex_ext_it_it_cut;
  //Tracker Plots
  TH1* bb_tracker_vertex_ext_cut;
  TH1* bb_tracker_vertex_int_gamma_tag_0_cut;
  TH1* bb_tracker_vertex_ext_fr_fr_cut;
  TH1* bb_tracker_vertex_ext_fr_it_cut;
  TH1* bb_tracker_vertex_ext_it_fr_cut;
  TH1* bb_tracker_vertex_ext_it_it_cut;


  ////BB ENERGY EXTERNAL HISTS
  TH1* bb_energy_vertex_gamma_tag_0_ext_cut;
  TH1* bb_energy_vertex_gamma_tag_1_ext_cut;
  TH1* bb_energy_vertex_gamma_tag_2_ext_cut;
  TH1* bb_energy_vertex_gamma_tag_3_ext_cut;

  TH1* average_anode_times;

  ////GAMMA TAG EXTERNAL
  TH1* gamma_tag_vertex_gamma_tag_0_ext_cut;
  TH1* gamma_tag_vertex_gamma_tag_1_ext_cut;
  TH1* gamma_tag_vertex_gamma_tag_2_ext_cut;
  TH1* gamma_tag_vertex_gamma_tag_3_ext_cut;

  ////GAMMA TAG EXTERNAL TIMING
  TH1* gamma_tag_1_time_bb0_vertex_gamma_tag_1_ext_cut;
  TH1* gamma_tag_1_time_bbavg_vertex_gamma_tag_1_ext_cut;
  TH1* gamma_tag_2_time_bb0_vertex_gamma_tag_2_ext_cut;
  TH1* gamma_tag_2_time_bbavg_vertex_gamma_tag_2_ext_cut;
  TH1* gamma_tag_3_time_bb0_vertex_gamma_tag_3_ext_cut;
  TH1* gamma_tag_3_time_bbavg_vertex_gamma_tag_3_ext_cut;


  //////EXTRA COMPARISON PLOTS
  TH1* bb_energy_vertex_gamma_tag_0_extPINT_cut;
  TH1* bb_energy_vertex_gamma_tag_0_ext_BADom_cut;
  TH1* bb_energy_vertex_gamma_tag_0_ext_BADom_BADg_cut;
  TH1* bb_energy_vertex_gamma_tag_0_int_BADom_cut;
  TH1* bb_energy_vertex_gamma_tag_0_int_BADom_BADg_cut;
  TH1* bb_energy_vertex_gamma_tag_0_intBASIC_cut;
  TH1* gamma_tag_time_no_real_gamma_int;
  TH1* bb_energy_vertex_int_BADom_BADg_cut;


  //prior to neutron events
  TH1* all_calo_hits_energy_before_neutron;
  TH1* all_calo_hits_average_energy_per_event_before_neutron;
  TH1* bb_energy_vertex_cut_before_neutron;
  TH1* tracks_per_event_hist_before_neutron;
  TH1* bb_energy_before_neutron;

  TH1* gamma_tag_neutron_BG;
  TH1* gamma_tag_neutron_BG_5_6;
  TH1* gamma_tag_1_gamma_neutron_BG_5_6;
  TH1* gamma_tag_gamma_BG_35_45;
  TH1* gamma_tag_1_gamma_gamma_BG_35_45;



  int counter_tracks_per_event[16] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
  
// Function to sort two vectors (time and energy) based on the time vector

bool is_OM_dead(std::vector<int> bad_OM_numbers, int om_number) {
    return std::find(bad_OM_numbers.begin(), bad_OM_numbers.end(), om_number) != bad_OM_numbers.end();
}





void find_dead_OMs(std::vector<int> &bad_OM_numbers) {
    std::string files[] = {
        "/sps/nemo/scratch/spratt/Falaise_testing/simulations/simulation_code_final/data/new_processing/dead_om_files/phase0.txt",
        "/sps/nemo/scratch/spratt/Falaise_testing/simulations/simulation_code_final/data/new_processing/dead_om_files/om_to_kill.txt"
    };

    std::set<int> unique_OMs;
    for (const auto& file : files) {
        std::ifstream in(file);
        if (!in.is_open()) {
            std::cerr << "Error: Could not open dead OM file " << file << std::endl;
            continue;
        }
        std::string line;
        while (std::getline(in, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream iss(line);
            int omNumber;
            if (iss >> omNumber) {
                if (unique_OMs.insert(omNumber).second) {
                    std::cout << "Found dead OM number: " << omNumber << std::endl;
                }
            }
        }
        in.close();
    }

    bad_OM_numbers.assign(unique_OMs.begin(), unique_OMs.end());
    std::cout << "Found " << bad_OM_numbers.size() << " unique bad OM numbers." << std::endl;
}

void find_cut_events(std::vector<int>& cut_events_number) {
  
    std::string cwd = std::filesystem::current_path().string();
    std::cout<<"Current working directory: "<<cwd<<std::endl;
    std::string neutron_capture_file = cwd + "/n_capture_gamma_events_list.root";
    TFile* file = TFile::Open(neutron_capture_file.c_str(), "READ");
    TTree* treeg = nullptr;
    file->GetObject("Event", treeg);

    int event_num_capture = 0;
    std::vector<double>* capture_position = nullptr;
    int element = 0;
    std::cout<<"Opening neutron capture file: "<<neutron_capture_file<<std::endl;
    treeg->SetBranchAddress("event_num", &event_num_capture);
    treeg->SetBranchAddress("capture_position", &capture_position);
    treeg->SetBranchAddress("element", &element);
    std::cout<<"Reading entries from neutron capture file"<<std::endl;

    Long64_t nentries = treeg->GetEntries();
    std::cout << "[DEBUG] Entries in treeg: " << nentries << std::endl;

    for (Long64_t i = 0; i < nentries; ++i) {
        Long64_t entryStatus = treeg->GetEntry(i);
        if (entryStatus <= 0) {
            std::cout << "[DEBUG] Skipping entry " << i << " (GetEntry returned " << entryStatus << ")" << std::endl;
            continue;
        }
        if (!capture_position) {
            std::cout << "[DEBUG] capture_position is nullptr at entry " << i << std::endl;
            continue;
        }
        std::cout << "[DEBUG] Processing entry " << i << ", event_num_capture: " << event_num_capture << std::endl;
        if (std::find(cut_events_number.begin(), cut_events_number.end(), event_num_capture) == cut_events_number.end()) {
            cut_events_number.push_back(event_num_capture);
            std::cout << "[DEBUG] Added event_num_capture: " << event_num_capture << std::endl;
        } else {
            std::cout << "[DEBUG] Duplicate event_num_capture: " << event_num_capture << " not added." << std::endl;
        }
    }
    std::cout << "[DEBUG] Finished processing treeg." << std::endl;

    file->Close();
}


void find_neutron_bg_event_time(std::vector<double_t>& neutron_bg_event_times, std::vector<int>& neutron_bg_run_num, int run_number) {
    std::string deadOMsFile = "/sps/nemo/scratch/spratt/Falaise_testing/simulations/simulation_code_final/data/new_processing/"
        + std::to_string(run_number) + "/2nu_plot_events_jan2026.txt";

    std::ifstream deadOMsStream(deadOMsFile);
    if (!deadOMsStream.is_open()) {
        std::cerr << "Error: Could not open file " << deadOMsFile << std::endl;
        neutron_bg_run_num.push_back(0);
        neutron_bg_event_times.push_back(4000000);
        return;
    }

    std::string line;
    while (std::getline(deadOMsStream, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        std::string first_token;
        iss >> first_token;
        if (first_token == "neutron_BG_event") {
            int event_num = 0;
            std::string tmp;
            double_t event_time = 0.0;
            if (iss >> event_num) {
                iss >> tmp;
                if (iss >> event_time) {
                    neutron_bg_run_num.push_back(event_num);
                    neutron_bg_event_times.push_back(event_time);
                    std::cout << "Found neutron_BG_event: num=" << event_num << ", time=" << event_time << std::endl;
                }
            }
        }
    }
    deadOMsStream.close();

    std::cout << "Found " << neutron_bg_event_times.size() << " neutron_BG_event times." << std::endl;
}




std::vector<double> find_stop_time(int true_run_number) {
    // File paths
    std::string stopTimesFile1 = "/sps/nemo/snemo/snemo_data/reco_data/UDD_betabeta_v1.list";
    std::string stopTimesFile2 = "/sps/nemo/snemo/snemo_data/reco_data/UDD_betabeta_v2.list";

    // Open the first stop times file
    std::ifstream stopTimesStream1(stopTimesFile1);
    if (!stopTimesStream1.is_open()) {
        std::cerr << "Error: Could not open stop times file " << stopTimesFile1 << std::endl;
        return {}; // Return an empty vector on error
    }

    // Variables to store stop and start times
    double stopTime = -1.0;
    double startTime = -1.0;
    std::string line;

    // Parse the first stop times file
    while (std::getline(stopTimesStream1, line)) {
        if (line.empty() || line[0] == '#') continue; // Skip empty lines or comments
        std::istringstream iss(line);
        int runNumber;
        double fileStartTime, duration, fileStopTime;
        if (iss >> runNumber >> fileStartTime >> duration >> fileStopTime) {
            if (runNumber == true_run_number) {
                stopTime = fileStopTime;
                startTime = fileStartTime;
                break;
            }
        }
    }
    stopTimesStream1.close();

    // If no matching run number is found in the first file, check the second file
    if (stopTime < 0) {
        std::ifstream stopTimesStream2(stopTimesFile2);
        if (!stopTimesStream2.is_open()) {
            std::cerr << "Error: Could not open stop times file " << stopTimesFile2 << std::endl;
            return {}; // Return an empty vector on error
        }

        while (std::getline(stopTimesStream2, line)) {
            if (line.empty() || line[0] == '#') continue; // Skip empty lines or comments
            std::istringstream iss(line);
            int runNumber;
            double fileStartTime, duration, fileStopTime;
            if (iss >> runNumber >> fileStartTime >> duration >> fileStopTime) {
                if (runNumber == true_run_number) {
                    stopTime = fileStopTime;
                    startTime = fileStartTime;
                    break;
                }
            }
        }
        stopTimesStream2.close();
    }

    // If no stop time is found in either file, return an empty vector
    if (stopTime < 0) {
        std::cerr << "Error: No matching run number found in either stop times file" << std::endl;
        return {0,-10}; // Return an empty vector on error
    }

    // Save the corresponding stop time and start time to a vector
    std::cout << "Found stop time: " << stopTime << " and start time: " << startTime
              << " for run number: " << true_run_number << std::endl;

    std::vector<double> start_stop_vector;
    start_stop_vector.push_back(startTime);
    start_stop_vector.push_back(stopTime);

    return start_stop_vector;
}



void initialise_om_histograms(std::vector<TH1D*>& hist_vec, std::string base_name, int number, int low, int high){ 
    // Initialize the vector of histograms
 hist_vec.reserve(1000); // Reserve space for 20 histograms

  int numHistograms=1000;
    // Initialize histograms in a separate loop
    for (int i = 0; i < numHistograms; ++i) {
        // Create a unique name and title for each histogram
        std::string name = base_name + std::to_string(i);
        std::string title = base_name + std::to_string(i);
        TH1D* hist = new TH1D(name.c_str(), title.c_str(), number, low, high);
        hist_vec.push_back(hist);
    }}

bool check_gamma_tag(double gamma_time, double bb_time){

  bool gamma_independent = false;

    if (abs(gamma_time-bb_time)>25){
      gamma_independent = true;}

return gamma_independent;
}

double getSigmaEnergy(const double energy, bool this_is_data) const {

  double energyResolution;
  if (this_is_data==true){
    energyResolution = 0.12;
  }
  if (this_is_data==false){
    energyResolution = 0.12;
  }

  double fwhm2sig = 1.0 / (2 * sqrt(2 * log(2.0)));
  return energyResolution * fwhm2sig * sqrt(energy / CLHEP::MeV);
}

double getSigmaTime(const double energy, bool this_is_data) const {
  double relaxationTime = 6.0;
  double energyResolution;
  if (this_is_data==true){
    energyResolution = 0.12;
  }
  if (this_is_data==false){
    energyResolution = 0.12;
  }
  double fwhm2sig = 1.0 / (2 * sqrt(2 * log(2.0)));
  // Have a look inside Gregoire Pichenot thesis(NEMO2) and
  // L. Simard parametrization for NEMO3 simulation
  const double sigma_e = energyResolution * fwhm2sig;
  return relaxationTime * sigma_e / sqrt(energy / CLHEP::MeV);
}

double get_beta(double _E)
{
    return TMath::Sqrt(_E * (_E + 2 * Constants::ELECTRON_MASS_MEV)) / (_E + Constants::ELECTRON_MASS_MEV);
}


double get_tTOF(double _l, double _beta)
{
    return _l/(_beta * Constants::LIGHT_SPEED);
}


double get_sigmaTot(double _tTOF, double _tExpSigma, double _E, double _ESigma)
{
    double m            = Constants::ELECTRON_MASS_MEV;

    double tExpSigma2   = _tExpSigma * _tExpSigma;

    double dfdb         = pow(_tTOF * _tTOF * m * m, 2) / 
                          pow(_E * (_E + m) * (_E + 2 * m), 2);  // this factor equals to (d(tTOF)/d(beta))^2 from propagating uncertainties of tTOF

    double ESigma2      = _ESigma * _ESigma;

    return tExpSigma2 + dfdb * ESigma2;
}

double get_chi2_ext(double _tExp[2], double _l[2], double _beta[2], double _sigmaTot[2]) 
{
    double c            = Constants::LIGHT_SPEED;
    double numerator    = pow(TMath::Abs(_tExp[1] - _tExp[0])  - (_l[1] / (_beta[1] * c)  + _l[0] / (_beta[0] * c)), 2);
    double denominator  = _sigmaTot[0] + _sigmaTot[1];

    return numerator / denominator;
}

double get_chi2_int(double _tExp[2], double _l[2], double _beta[2], double _sigmaTot[2]) 
{
    double c            = Constants::LIGHT_SPEED;
    double numerator    = pow((_tExp[1] - _l[1] / (_beta[1] * c)) - (_tExp[0] - _l[0] / (_beta[0] * c)), 2);
    double denominator  = _sigmaTot[0] + _sigmaTot[1];

    return numerator / denominator;
}



void sort_vectors_by_time(std::vector<double>& time, std::vector<double>& energy) {
    // Create a vector of indices
    std::vector<size_t> indices(time.size());
    for (size_t i = 0; i < indices.size(); ++i) {
        indices[i] = i;
    }

    // Sort the indices based on the values in the time vector
    std::sort(indices.begin(), indices.end(), [&time](size_t i1, size_t i2) {
        return time[i1] < time[i2];
    });

    // Create reordered vectors
    std::vector<double> sorted_time(time.size());
    std::vector<double> sorted_energy(energy.size());
    for (size_t i = 0; i < indices.size(); ++i) {
        sorted_time[i] = time[indices[i]];
        sorted_energy[i] = energy[indices[i]];
    }

    // Replace the original vectors with the sorted ones
    time = sorted_time;
    energy = sorted_energy;
}

TH1F* createLogBinnedHist(const char* name, const char* title, int nBins, double xMin, double xMax) {
    if (xMin <= 0) xMin = 1e-3; // Avoid log(0) or negative
    std::vector<double> binEdges(nBins + 1);
    double logMin = std::log10(xMin);
    double logMax = std::log10(xMax);
    double binWidth = (logMax - logMin) / nBins;
    for (int i = 0; i <= nBins; ++i) {
        binEdges[i] = std::pow(10, logMin + i * binWidth);
    }
    return new TH1F(name, title, nBins, binEdges.data());
}


void plot_x_bin_averages(TGraph*& graph, TH2* mass_hist) {
    if (!mass_hist) {
        std::cerr << "Error: mass_hist is null!" << std::endl;
        return;
    }
   // mass_hist->RebinX(5);
    int n_bins_x = mass_hist->GetNbinsX(); // Number of x bins
    std::vector<double> x_values;         // Store x-bin centers
    std::vector<double> y_averages;       // Store y-bin averages for each x-bin

    // Loop over x bins
    for (int i = 1; i <= n_bins_x; ++i) {
        // Get the projection of the current x-bin along the y-axis
        TH1D* y_projection = mass_hist->ProjectionY("_py", i, i);

        // Calculate the average of the y-projection
        double average = y_projection->GetMean();

        // Store the x-bin center and the calculated average
        x_values.push_back(mass_hist->GetXaxis()->GetBinCenter(i));
        y_averages.push_back(average);

        // Clean up the dynamically created projection
        delete y_projection;
    }

    // Create a TGraph to plot the averages
    graph = new TGraph(n_bins_x, &x_values[0], &y_averages[0]);
    graph->SetTitle("Average of Y Projections for Each X Bin;X Bin Center;Average Y Value");
    graph->SetMarkerStyle(20);
    graph->SetLineColor(kBlue);

}

bool check_omnums(std::vector<std::array<int, 4>> omnum_vec_full){

for (int i=0;i<omnum_vec_full.size();i++){
  for (int j=0;j<omnum_vec_full.size();j++)
if (i!=j){

if (omnum_vec_full.at(i)[0]==omnum_vec_full.at(j)[0] && omnum_vec_full.at(i)[1]==omnum_vec_full.at(j)[1]){

if (abs(omnum_vec_full.at(i)[2]-omnum_vec_full.at(j)[2])<2 && abs(omnum_vec_full.at(i)[3]-omnum_vec_full.at(j)[3])<2){
  //std::cout<<"found a match"<<std::endl;
  return false;   }}}}


return true;
  
}

  // Macro to register the module
  DPP_MODULE_REGISTRATION_INTERFACE(falaise_skeleton_module_ptd);

};

////////////////////////////////////////////////////////////////////

// Macro to add the module in the global register of data processing modules:
// The module defined by this class 'falaise_skeleton_module_ptd' will be registered
// with the label ID 'FalaiseSkeletonModule_PTD' (to use in pipeline configuration file)
DPP_MODULE_REGISTRATION_IMPLEMENT(falaise_skeleton_module_ptd, "FalaiseSkeletonModule_PTD")

falaise_skeleton_module_ptd::falaise_skeleton_module_ptd()
{

gSystem->Load("libHist");


log_file.open("2nu_plot_events_jan2026.txt");
gamma_event_time={0};
stop_time=0;
start_time_ns=0;
start_time_seconds=0;
start_time_ps=0;
run_num=-1;

bad_OM_numbers = {-1};

neutron_bg_event_time={};
neutron_bg_event_num={};
cut_events_number={};


save_file = new TFile("analysis_output_jan_2026.root", "RECREATE");


//FILL EXTRACTION TREE
ee_int_root_file = new TFile("ee_int.root", "RECREATE");
ee_int_tree      = new TTree("ee_int_tree", "ee interaction tree");
ee_int_tree->Branch("run_num_eeintroot",   &run_num_eeintroot,   "run_num_eeintroot/I");
ee_int_tree->Branch("event_num_eeintroot", &event_num_eeintroot, "event_num_eeintroot/I");
ee_int_tree->Branch("group_num_eeintroot", &group_num_eeintroot, "group_num_eeintroot/I");
ee_int_tree->Branch("event_time_eeintroot", &event_time_eeintroot, "event_time_eeintroot/D");
ee_int_tree->Branch("track_1_direction_eeintroot", &track_1_direction_eeintroot);
ee_int_tree->Branch("track_2_direction_eeintroot", &track_2_direction_eeintroot);
ee_int_tree->Branch("track_1_length_eeintroot", &track_1_length_eeintroot, "track_1_length_eeintroot/D");
ee_int_tree->Branch("track_2_length_eeintroot", &track_2_length_eeintroot, "track_2_length_eeintroot/D");
ee_int_tree->Branch("vertex_pos_eeintroot", &vertex_pos_eeintroot);
ee_int_tree->Branch("om1_num_eeintroot", &om1_num_eeintroot, "om1_num_eeintroot/I");
ee_int_tree->Branch("om2_num_eeintroot", &om2_num_eeintroot, "om2_num_eeintroot/I");
ee_int_tree->Branch("om_time_1_eeintroot", &om_time_1_eeintroot, "om_time_1_eeintroot/D");
ee_int_tree->Branch("om_time_2_eeintroot", &om_time_2_eeintroot, "om_time_2_eeintroot/D");
ee_int_tree->Branch("bb_en_eeintroot",  &bb_en_eeintroot,  "bb_en_eeintroot/D");
ee_int_tree->Branch("om1_en_eeintroot", &om1_en_eeintroot, "om1_en_eeintroot/D");
ee_int_tree->Branch("om2_en_eeintroot", &om2_en_eeintroot, "om2_en_eeintroot/D");




ee_ext_root_file = new TFile("ee_ext.root", "RECREATE");
single_electron = new TFile("single_electron.root", "RECREATE");

tracks_per_event_hist = new TH1F("tracks_per_event_hist", "tracks_per_event_hist", 10, 0, 10);
tracks_per_event_with_partial_assoc_calo_hist = new TH1F("tracks_per_event_with_partial_assoc_calo_hist", "tracks_per_event_with_partial_assoc_calo_hist", 10, 0, 10);
tracks_per_event_with_all_assoc_calo_hist = new TH1F("tracks_per_event_with_all_assoc_calo_hist", "tracks_per_event_with_all_assoc_calo_hist", 10, 0, 10);

//TIMING PLOTS

// Parameters

time_difference_between_gamma_and_capture = createLogBinnedHist(
    "time_difference_between_gamma_and_capture",
    "time_difference_between_gamma_and_capture",
    20000, 1, 5e6
);

time_difference_between_gamma_and_any  = createLogBinnedHist(
    "time_difference_between_gamma_and_any",
    "time_difference_between_gamma_and_any",
    20000, 1, 5e6
);

time_difference_between_gamma_and_capture_lin = new TH1F("time_difference_between_gamma_and_capture_lin", "time_difference_between_gamma_and_capture_lin", 20000, -1000, 5e6);
time_difference_between_gamma_and_any_lin = new TH1F("time_difference_between_gamma_and_any_lin", "time_difference_between_gamma_and_any_lin", 20000, -1000, 5e6);
all_calo_hits_energy = new TH1F("all_calo_hits_energy", "all_calo_hits_energy", 5000, 0, 50);
all_calo_hits_average_energy_per_event = new TH1F("all_calo_hits_average_energy_per_event", "all_calo_hits_average_energy_per_event", 5000, 0, 50);


//1 TRACK EVENTS
energy_one_track_events_no_gamma = new TH1F("energy_one_track_events_no_gamma", "energy_one_track_events_no_gamma",  5000, 0, 50);
energy_one_track_events = new TH1F("energy_one_track_events", "energy_one_track_events",  5000, 0, 50);
energy_gamma_one_track_events_full = new TH1F("energy_gamma_one_track_events_full", "energy_gamma_one_track_events_full",  5000, 0, 50);
energy_gamma_one_track_events_split = new TH1F("energy_gamma_one_track_events_split", "energy_gamma_one_track_events_split",  5000, 0, 50);
energy_gamma_one_track_events_1_gamma = new TH1F("energy_gamma_one_track_events_1_gamma", "energy_gamma_one_track_events_1_gamma",  5000, 0, 50);


//3 TRACK EVENTS 

energy_three_track_events = new TH1F("energy_three_track_events", "energy_three_track_events", 5000, 0, 50);
combined_gamma_tag_energy_3_track = new TH1F("combined_gamma_tag_energy_3_track", "combined_gamma_tag_energy_3_track", 200, 0, 10);
combined_gamma_tag_energy_3_track_and_gamma_tags = new TH1F("combined_gamma_tag_energy_3_track_and_gamma_tags", "combined_gamma_tag_energy_3_track_and_gamma_tags", 200, 0, 10);
energy_three_track_pp_events = new TH1F("energy_three_track_pp_events", "energy_three_track_pp_events", 5000, 0, 50);
combined_gamma_tag_energy_3_track_pp = new TH1F("combined_gamma_tag_energy_3_track_pp", "combined_gamma_tag_energy_3_track_pp", 200, 0, 10);
combined_gamma_tag_energy_3_track_pp_and_gamma_tags = new TH1F("combined_gamma_tag_energy_3_track_pp_and_gamma_tags", "combined_gamma_tag_energy_3_track_pp_and_gamma_tags", 200, 0, 10);

event_rate_hist = new TH1F("event_rate_hist", "event_rate_hist", 60, 0, 3600);

//4 TRACK EVENTS 

energy_four_track_events = new TH1F("energy_four_track_events", "energy_four_track_events",  5000, 0, 50);
energy_four_track_gamma_tag1 = new TH1F("energy_four_track_gamma_tag1", "energy_four_track_gamma_tag1",  5000, 0, 50);
energy_four_track_pp_events = new TH1F("energy_four_track_pp_events", "energy_four_track_pp_events",  5000, 0, 50);
energy_four_track_pp_gamma_tag1 = new TH1F("energy_four_track_pp_gamma_tag1", "energy_four_track_pp_gamma_tag1",  5000, 0, 50);

Pext_hist = new TH1F("Pext_hist", "Pext_hist", 1000, 0, 1);
Pint_hist = new TH1F("Pint_hist", "Pint_hist", 1000, 0, 1);
vertex_distance_hist = new TH1F("vertex_distance_hist", "vertex_distance_hist", 1000, 0, 1000);

bb_energy_time_2D_vertex_cut = new TH2D("bb_energy_time_2D_vertex_cut", "bb_energy_time_2D_vertex_cut",200, -10, 10,200,0,10);
bb_energy_PEXT_PINT_3D_vertex_cut = new TH3D("bb_energy_PEXT_PINT_3D_vertex_cut", "bb_energy_PEXT_PINT_3D_vertex_cut", 100, 0,10,100,0,1,100,0,1);

bb_energy = new TH1F("bb_energy", "bb_energy", 5000, 0, 50);
bb_energy_vertex_cut = new TH1F("bb_energy_vertex_cut", "bb_energy_vertex_cut", 5000, 0, 50);
bb_energy_vertex_int_cut = new TH1F("bb_energy_vertex_int_cut", "bb_energy_vertex_int_cut", 5000, 0, 50);
bb_energy_vertex_gamma_tag_0_int_cut = new TH1F("bb_energy_vertex_gamma_tag_0_int_cut", "bb_energy_vertex_gamma_tag_0_int_cut",5000, 0, 50);
bb_energy_vertex_gamma_tag_0_int_300mincalo_cut = new TH1F("bb_energy_vertex_gamma_tag_0_int_300mincalo_cut", "bb_energy_vertex_gamma_tag_0_int_300mincalo_cut", 5000, 0, 50);
bb_energy_vertex_gamma_tag_0_int_300mincalo_noptdcalos_cut = new TH1F("bb_energy_vertex_gamma_tag_0_int_300mincalo_noptdcalos_cut", "bb_energy_vertex_gamma_tag_0_int_300mincalo_noptdcalos_cut",5000, 0, 50);
bb_energy_vertex_ext_after_gamma_cut = new TH1F("bb_energy_vertex_ext_after_gamma_cut", "bb_energy_vertex_ext_after_gamma_cut", 5000, 0, 50);


bb_time_vertex_gamma_tag_0_cut = new TH1F("bb_time_vertex_gamma_tag_0_cut", "bb_time_vertex_gamma_tag_0_cut", 5000, 0, 50);
gamma_tag_vertex_gamma_tag_1_int_cut = new TH1F("gamma_tag_vertex_gamma_tag_1_int_cut", "gamma_tag_vertex_gamma_tag_1_int_cut", 5000, 0, 50);
total_energy_vertex_gamma_tag_0_ext_cut = new TH1F("total_energy_vertex_gamma_tag_0_ext_cut", "total_energy_vertex_gamma_tag_0_ext_cut", 5000, 0, 50);

bb_energy_vertex_ext_cut = new TH1F("bb_energy_vertex_ext_cut", "bb_energy_vertex_ext_cut", 5000, 0, 50);
bb_energy_vertex_gamma_tag_0_ext_cut = new TH1F("bb_energy_vertex_gamma_tag_0_ext_cut", "bb_energy_vertex_gamma_tag_0_ext_cut", 5000, 0, 50);
bb_energy_vertex_gamma_tag_1_ext_cut = new TH1F("bb_energy_vertex_gamma_tag_1_ext_cut", "bb_energy_vertex_gamma_tag_1_ext_cut", 5000, 0, 50);
bb_energy_vertex_gamma_tag_2_ext_cut = new TH1F("bb_energy_vertex_gamma_tag_2_ext_cut", "bb_energy_vertex_gamma_tag_2_ext_cut", 5000, 0, 50);
bb_energy_vertex_gamma_tag_3_ext_cut = new TH1F("bb_energy_vertex_gamma_tag_3_ext_cut", "bb_energy_vertex_gamma_tag_3_ext_cut", 5000, 0, 50);

gamma_tag_vertex_gamma_tag_0_ext_cut = new TH1F("gamma_tag_vertex_gamma_tag_0_ext_cut", "gamma_tag_vertex_gamma_tag_0_ext_cut", 5000, 0, 50);
gamma_tag_vertex_gamma_tag_1_ext_cut = new TH1F("gamma_tag_vertex_gamma_tag_1_ext_cut", "gamma_tag_vertex_gamma_tag_1_ext_cut", 5000, 0, 50);
gamma_tag_vertex_gamma_tag_2_ext_cut = new TH1F("gamma_tag_vertex_gamma_tag_2_ext_cut", "gamma_tag_vertex_gamma_tag_2_ext_cut", 5000, 0, 50);
gamma_tag_vertex_gamma_tag_3_ext_cut = new TH1F("gamma_tag_vertex_gamma_tag_3_ext_cut", "gamma_tag_vertex_gamma_tag_3_ext_cut", 5000, 0, 50);

gamma_tag_1_time_bb0_vertex_gamma_tag_1_ext_cut = new TH1F("gamma_tag_1_time_bb0_vertex_gamma_tag_1_ext_cut", "gamma_tag_1_time_bb0_vertex_gamma_tag_1_ext_cut", 1000, -200, 200);
gamma_tag_1_time_bbavg_vertex_gamma_tag_1_ext_cut = new TH1F("gamma_tag_1_time_bbavg_vertex_gamma_tag_1_ext_cut", "gamma_tag_1_time_bbavg_vertex_gamma_tag_1_ext_cut", 1000, -200, 200);
gamma_tag_2_time_bb0_vertex_gamma_tag_2_ext_cut = new TH1F("gamma_tag_2_time_bb0_vertex_gamma_tag_2_ext_cut", "gamma_tag_2_time_bb0_vertex_gamma_tag_2_ext_cut", 1000, -200, 200);
gamma_tag_2_time_bbavg_vertex_gamma_tag_2_ext_cut = new TH1F("gamma_tag_2_time_bbavg_vertex_gamma_tag_2_ext_cut", "gamma_tag_2_time_bbavg_vertex_gamma_tag_2_ext_cut", 1000, -200, 200);
gamma_tag_3_time_bb0_vertex_gamma_tag_3_ext_cut = new TH1F("gamma_tag_3_time_bb0_vertex_gamma_tag_3_ext_cut", "gamma_tag_3_time_bb0_vertex_gamma_tag_3_ext_cut", 1000, -200, 200);
gamma_tag_3_time_bbavg_vertex_gamma_tag_3_ext_cut = new TH1F("gamma_tag_3_time_bbavg_vertex_gamma_tag_3_ext_cut", "gamma_tag_3_time_bbavg_vertex_gamma_tag_3_ext_cut", 1000, -200, 200);

initialise_om_histograms(om_bb_spec_hists,"ee_int_0_gamma_om_",1000,0,10);

Pint_Pext_hist = new TH2D("Pint_Pext_hist", "Pint_Pext_hist",200, 0, 1,200,0,1);
Pint_deltat_hist = new TH2D("Pint_deltat_hist", "Pint_deltat_hist",200, 0, 1,200,-10,10);
Pext_deltat_hist = new TH2D("Pext_deltat_hist", "Pext_deltat_hist",200, 0, 1,200,-10,10);
internal_external_basic_plots = new TH2D("internal_external_basic_plots", "internal_external_basic_plots",1000, -100, 100,1000,-100,100);
track_length_vs_delta_t = new TH2D("track_length_vs_delta_t", "track_length_vs_delta_t",200, -10, 10,500,0,1500);
beta_vs_delta_t = new TH2D("beta_vs_delta_t", "beta_vs_delta_t",200, -10, 10,200,0,1);
tof_vs_delta_t = new TH2D("tof_vs_delta_t", "tof_vs_delta_t",200, -10, 10,200,0,10);
delta_text_hist = new TH1F("delta_text_hist", "delta_text_hist",200, -10, 10);
delta_tint_hist = new TH1F("delta_tint_hist", "delta_tint_hist",200, -10, 10);
delta_the_exp_ext = new TH2D("delta_the_exp_ext", "delta_the_exp_ext",200, -15, 15,200, -15, 15);
delta_the_exp_int = new TH2D("delta_the_exp_int", "delta_the_exp_int",200, -15, 15,200, -15, 15);
bb_pext_hist = new TH2D("bb_pext_hist", "bb_pext_hist",200, 0,1,200,0,10);


gamma_tag_vertex_gamma_tag_1_int_epair_cut = new TH1F("gamma_tag_vertex_gamma_tag_1_int_epair_cut", "gamma_tag_vertex_gamma_tag_1_int_epair_cut",5000, 0, 50);
bb_energy_vertex_gamma_tag_1_int_epair_cut = new TH1F("bb_energy_vertex_gamma_tag_1_int_epair_cut", "bb_energy_vertex_gamma_tag_1_int_epair_cut",5000, 0, 50);
bb_energy_vertex_gamma_tag_1_int_cut = new TH1F("bb_energy_vertex_gamma_tag_1_int_cut", "bb_energy_vertex_gamma_tag_1_int_cut",5000, 0, 50);

///////EXTRA COMPARISON PLOTS
bb_energy_vertex_gamma_tag_0_extPINT_cut = new TH1F("bb_energy_vertex_gamma_tag_0_extPINT_cut", "bb_energy_vertex_gamma_tag_0_extPINT_cut",  5000, 0, 50);
bb_energy_vertex_gamma_tag_0_ext_BADom_cut = new TH1F("bb_energy_vertex_gamma_tag_0_ext_BADom_cut", "bb_energy_vertex_gamma_tag_0_ext_BADom_cut",  5000, 0, 50);
bb_energy_vertex_gamma_tag_0_ext_BADom_BADg_cut = new TH1F("bb_energy_vertex_gamma_tag_0_ext_BADom_BADg_cut", "bb_energy_vertex_gamma_tag_0_ext_BADom_BADg_cut",  5000, 0, 50);
bb_energy_vertex_gamma_tag_0_int_BADom_cut = new TH1F("bb_energy_vertex_gamma_tag_0_int_BADom_cut", "bb_energy_vertex_gamma_tag_0_int_BADom_cut",  5000, 0, 50);
bb_energy_vertex_gamma_tag_0_int_BADom_BADg_cut = new TH1F("bb_energy_vertex_gamma_tag_0_int_BADom_BADg_cut", "bb_energy_vertex_gamma_tag_0_int_BADom_BADg_cut", 5000, 0, 50);
bb_energy_vertex_gamma_tag_0_intBASIC_cut = new TH1F("bb_energy_vertex_gamma_tag_0_intBASIC_cut", "bb_energy_vertex_gamma_tag_0_intBASIC_cut",  5000, 0, 50);

average_anode_times = new TH1F("average_anode_times", "average_anode_times", 500, -20000, 20000);

gamma_tag_time_no_real_gamma_int = new TH1F("real_gamma_tag_0_timings_plot", "real_gamma_tag_0_timings_plot", 10000, -10000, 10000);
bb_energy_vertex_int_BADom_BADg_cut = new TH1F("bb_energy_vertex_int_BADom_BADg_cut", "bb_energy_vertex_int_BADom_BADg_cut",  5000, 0, 50);

all_calo_hits_energy_before_neutron = new TH1F("all_calo_hits_energy_before_neutron", "all_calo_hits_energy_before_neutron", 5000, 0, 50);
all_calo_hits_average_energy_per_event_before_neutron = new TH1F("all_calo_hits_average_energy_per_event_before_neutron", "all_calo_hits_average_energy_per_event_before_neutron", 5000, 0, 50);
bb_energy_vertex_cut_before_neutron = new TH1F("bb_energy_vertex_cut_before_neutron", "bb_energy_vertex_cut_before_neutron", 5000, 0, 50);
tracks_per_event_hist_before_neutron = new TH1F("tracks_per_event_hist_before_neutron", "tracks_per_event_hist_before_neutron", 10, 0, 10);
bb_energy_before_neutron = new TH1F("bb_energy_before_neutron", "bb_energy_before_neutron", 5000, 0, 50);
gamma_tag_neutron_BG = new TH1F("gamma_tag_neutron_BG", "gamma_tag_neutron_BG", 5000, 0, 50);
gamma_tag_neutron_BG_5_6  = new TH1F("gamma_tag_neutron_BG_5_6", "gamma_tag_neutron_BG_5_6", 5000, 0, 50);
gamma_tag_1_gamma_neutron_BG_5_6 = new TH1F("gamma_tag_1_gamma_neutron_BG_5_6", "gamma_tag_1_gamma_neutron_BG_5_6", 5000, 0, 50);
gamma_tag_gamma_BG_35_45  = new TH1F("gamma_tag_gamma_BG_35_45", "gamma_tag_gamma_BG_35_45", 5000, 0, 50);
gamma_tag_1_gamma_gamma_BG_35_45 = new TH1F("gamma_tag_1_gamma_gamma_BG_35_45", "gamma_tag_1_gamma_gamma_BG_35_45", 5000, 0, 50);


//BB SIDE DEPENDANT TOPOLOGY CUTS
bb_energy_vertex_ext_fr_fr_cut = new TH1F("bb_energy_vertex_ext_fr_fr_cut", "bb_energy_vertex_ext_fr_fr_cut", 5000, 0, 50);
bb_energy_vertex_ext_fr_it_cut = new TH1F("bb_energy_vertex_ext_fr_it_cut", "bb_energy_vertex_ext_fr_it_cut", 5000, 0, 50);
bb_energy_vertex_ext_it_fr_cut = new TH1F("bb_energy_vertex_ext_it_fr_cut", "bb_energy_vertex_ext_it_fr_cut", 5000, 0, 50);
bb_energy_vertex_ext_it_it_cut = new TH1F("bb_energy_vertex_ext_it_it_cut", "bb_energy_vertex_ext_it_it_cut", 5000, 0, 50);

bb_energy_vertex_int_it_it_cut = new TH1F("bb_energy_vertex_int_it_it_cut", "bb_energy_vertex_int_it_it_cut", 5000, 0, 50);
bb_energy_vertex_int_fr_fr_cut = new TH1F("bb_energy_vertex_int_fr_fr_cut", "bb_energy_vertex_int_fr_fr_cut", 5000, 0, 50);
bb_energy_vertex_int_fr_it_cut = new TH1F("bb_energy_vertex_int_fr_it_cut", "bb_energy_vertex_int_fr_it_cut", 5000, 0, 50);

//Vertex plots
bb_VERTEX_vertex_ext_cut  = new TH2F("bb_VERTEX_vertex_ext_cut", "bb_VERTEX_vertex_ext_cut", 200, -3000, 3000, 200, -1500, 1500);
bb_VERTEX_vertex_int_gamma_tag_0_cut  = new TH2F("bb_VERTEX_vertex_int_gamma_tag_0_cut", "bb_VERTEX_vertex_int_gamma_tag_0_cut", 200, -3000, 3000, 200, -1500, 1500);
bb_VERTEX_vertex_ext_fr_fr_cut  = new TH2F("bb_VERTEX_vertex_ext_fr_fr_cut", "bb_VERTEX_vertex_ext_fr_fr_cut",200, -3000, 3000, 200, -1500, 1500);
bb_VERTEX_vertex_ext_fr_it_cut  = new TH2F("bb_VERTEX_vertex_ext_fr_it_cut", "bb_VERTEX_vertex_ext_fr_it_cut",200, -3000, 3000, 200, -1500, 1500);
bb_VERTEX_vertex_ext_it_fr_cut  = new TH2F("bb_VERTEX_vertex_ext_it_fr_cut", "bb_VERTEX_vertex_ext_it_fr_cut", 200, -3000, 3000, 200, -1500, 1500);
bb_VERTEX_vertex_ext_it_it_cut  = new TH2F("bb_VERTEX_vertex_ext_it_it_cut", "bb_VERTEX_vertex_ext_it_it_cut", 200, -3000, 3000, 200, -1500, 1500);
//Calo Plots
bb_calo_vertex_ext_cut   = new TH1F("bb_calo_vertex_ext_cut", "bb_calo_vertex_ext_cut", 700, 0, 700);
bb_calo_vertex_int_gamma_tag_0_cut  = new TH1F("bb_calo_vertex_int_gamma_tag_0_cut", "bb_calo_vertex_int_gamma_tag_0_cut", 700, 0, 700);
bb_calo_vertex_ext_fr_fr_cut  = new TH1F("bb_calo_vertex_ext_fr_fr_cut", "bb_calo_vertex_ext_fr_fr_cut", 700, 0, 700);
bb_calo_vertex_ext_fr_it_cut  = new TH1F("bb_calo_vertex_ext_fr_it_cut", "bb_calo_vertex_ext_fr_it_cut", 700, 0, 700);
bb_calo_vertex_ext_it_fr_cut  = new TH1F("bb_calo_vertex_ext_it_fr_cut", "bb_calo_vertex_ext_it_fr_cut", 700, 0, 700);
bb_calo_vertex_ext_it_it_cut  = new TH1F("bb_calo_vertex_ext_it_it_cut", "bb_calo_vertex_ext_it_it_cut", 700, 0, 700);
//Tracker Plots
bb_tracker_vertex_ext_cut = new TH1F("bb_tracker_vertex_ext_cut", "bb_tracker_vertex_ext_cut", 2036, 0, 2036);
bb_tracker_vertex_int_gamma_tag_0_cut = new TH1F("bb_tracker_vertex_int_gamma_tag_0_cut", "bb_tracker_vertex_int_gamma_tag_0_cut", 2036, 0, 2036);
bb_tracker_vertex_ext_fr_fr_cut = new TH1F("bb_tracker_vertex_ext_fr_fr_cut", "bb_tracker_vertex_ext_fr_fr_cut", 2036, 0, 2036);
bb_tracker_vertex_ext_fr_it_cut = new TH1F("bb_tracker_vertex_ext_fr_it_cut", "bb_tracker_vertex_ext_fr_it_cut", 2036, 0, 2036);
bb_tracker_vertex_ext_it_fr_cut = new TH1F("bb_tracker_vertex_ext_it_fr_cut", "bb_tracker_vertex_ext_it_fr_cut", 2036, 0, 2036);
bb_tracker_vertex_ext_it_it_cut = new TH1F("bb_tracker_vertex_ext_it_it_cut", "bb_tracker_vertex_ext_it_it_cut", 2036, 0, 2036);



}


falaise_skeleton_module_ptd::~falaise_skeleton_module_ptd()
{


  std::cout<<"saving ee interaction tree"<<std::endl;

  ee_int_root_file->cd();
  ee_int_tree->Write();
  ee_int_root_file->Close();
  delete ee_int_root_file;


  std::cout<<"saving histograms"<<std::endl;
  log_file.close();
  save_file->cd();

  event_rate_hist->Write();
  vertex_distance_hist->Write();
  bb_energy->Write();
  bb_energy_vertex_ext_after_gamma_cut->Write();
  bb_energy_vertex_ext_cut->Write();
  bb_energy_vertex_cut->Write();
  bb_energy_time_2D_vertex_cut->Write();
  bb_energy_PEXT_PINT_3D_vertex_cut->Write();
  bb_energy_vertex_gamma_tag_0_int_cut->Write();
  save_file->Close();
  delete save_file;


  std::cout << "falaise_skeleton_module_ptd::~falaise_skeleton_module_ptd() called" << std::endl;

}


void falaise_skeleton_module_ptd::initialize (const datatools::properties & module_properties, datatools::service_manager &, dpp::module_handle_dict_type &)
{
  std::cout << "falaise_skeleton_module_ptd::initialize() called" << std::endl;
  event_number=0;

  if ( module_properties.has_key("ptd_details"))
    ptd_details = module_properties.fetch_boolean("ptd_details");
  else ptd_details = false;

  if ( module_properties.has_key("ttd_details"))
    ttd_details = module_properties.fetch_boolean("ttd_details");
  else ttd_details = false;

  if ( module_properties.has_key("tracker_details"))
    sd_tracker_details = module_properties.fetch_boolean("tracker_details");
  else sd_tracker_details = false;

    udd_event_counter = 0;

  // if ( module_properties.has_key("calo_details"))
  //   udd_calo_details = module_properties.fetch_boolean("calo_details");
  // else udd_calo_details = false;

  if ( module_properties.has_key("calo_details"))
    cd_calo_details = module_properties.fetch_boolean("calo_details");
  else cd_calo_details = false;



    std::cout << "falaise_skeleton_module_cd::initialize() called" << std::endl;

  cd_event_counter = 0;

  if ( module_properties.has_key("calo_details"))
    cd_calo_details = module_properties.fetch_boolean("calo_details");
  else cd_calo_details = false;

  if ( module_properties.has_key("tracker_details"))
    cd_tracker_details = module_properties.fetch_boolean("tracker_details");
  else cd_tracker_details = false;








  this->_set_initialized(true);
}



bool are_first_directions_within_tolerance(const vector<geomtools::vector_3d>& first_direction_vec, double tolerance = 0.15) {
    // Ensure there are at least two direction vectors to compare
    if (first_direction_vec.size() < 2) {
        return false; // Not enough vectors to compare
    }

    // Get the first two direction vectors
    const auto& dir1 = first_direction_vec.at(0);
    const auto& dir2 = first_direction_vec.at(1);

    // Check if the difference in each component is within the tolerance
    return (std::abs(dir1.x() - dir2.x()) <= tolerance) &&
           (std::abs(dir1.y() - dir2.y()) <= tolerance) &&
           (std::abs(dir1.z() - dir2.z()) <= tolerance);
}

bool are_vertex_positions_valid(const std::vector<double>& vertex_posx_vec,
                                const std::vector<double>& vertex_posy_vec,
                                const std::vector<double>& vertex_posz_vec) {
   
    if (vertex_posx_vec.at(0) == -1 || vertex_posx_vec.at(1) == -1 ||
        vertex_posy_vec.at(0) == -1 || vertex_posy_vec.at(1) == -1 ||
        vertex_posz_vec.at(0) == -1 || vertex_posz_vec.at(1) == -1) {
      
        return false;
    }

    return true;
}




dpp::chain_module::process_status falaise_skeleton_module_ptd::process(datatools::things & event) {

  // ============================================================================
  //  NOTE:
  //  This function performs event-by-event analysis using Falaise/SNEMO banks:
  //    - EH  : event_header (run/event IDs + timestamp)
  //    - PTD : particle_track_data (reconstructed tracks, vertices etc.)
  //    - pCD : precalibrated_data (links from PTD tracker hits back to pCD hits)
  //    - CD  : calibrated_data (calibrated calorimeter hits used for gamma tagging)
  //
  //  Major responsibilities:
  //    1) Compute time since run start and optionally stop processing after "stop_time"
  //    2) Load run-level metadata (bad OMs, neutron background timing list, stop time)
  //    3) Loop over PTD tracks and build per-track vectors (energy/time/vertex/length/etc.)
  //       while applying "uniqueness" logic to avoid duplicate track fits and multi-calo hits
  //    4) Loop over CD calo hits to build a "gamma-tag" list = calo hits NOT matched to tracks
  //    5) Cluster tracks into separate "grouped events" based on anode time proximity
  //    6) Run physics selections depending on group size (1,2,3,4 tracks) and fill histograms
  //    7) For 2-track groups, compute vertex consistency, delayed-alpha rejection,
  //       and internal/external discrimination using TOF-like variables (Pint/Pext etc.)
  //
  //
  // ============================================================================


  // ============================================================================
  // (Optional debug / UDD browsing block)
  // - Commented out. Would inspect raw/unified digitized calorimeter hits and print times.
  // ============================================================================
  //std::cout<<"Event number: "<<event_number<<std::endl;
  // const snemo::datamodel::unified_digitized_data & UDD = event.get<snemo::datamodel::unified_digitized_data>("UDD");
  //   const int32_t & run_id = UDD.get_run_id();
  //   const int32_t & event_id = UDD.get_event_id();
  //   std::cout << "======== UDD bank of run " << run_id << " event " << event_id << " ========" << std::endl;
  //   const auto & udd_calo_hits = UDD.get_calorimeter_hits();
  //   std::cout << "=> " << udd_calo_hits.size() << " calo hit(s)" << std::endl;
  //       for (const auto & udd_calo_hit : udd_calo_hits)
  // 	{
  // 	  const geomtools::geom_id & udd_calo_geom_id = udd_calo_hit->get_geom_id();
  // 	  const float udd_calo_fwmeas_baseline_mv = (udd_calo_hit->get_fwmeas_baseline()/16.0) * CALO_ADC2MV;
  // 	  const float udd_calo_fwmeas_amplitude_mv = (udd_calo_hit->get_fwmeas_peak_amplitude()/8.0) * CALO_ADC2MV;
  // 	  const float udd_calo_fwmeas_charge_nvs = udd_calo_hit->get_fwmeas_charge() * 1e-3 * CALO_ADC2MV * CALO_SAMPLING_PERIOD_NS;
  // 	  const float udd_calo_time_cfd_ns = (udd_calo_hit->get_fwmeas_rising_cell()/256.0) * CALO_SAMPLING_PERIOD_NS;
  // 	  std::cout << " time = " << udd_calo_time_cfd_ns << " ns" << std::endl;
  // 	}


  // ============================================================================
  // (Optional) Early exit if PTD is missing
  // - Also commented out.
  // ============================================================================
  // if (!event.has("PTD")) {
  //   event_number++;
  //   return dpp::base_module::PROCESS_SUCCESS;
  // }


  // ============================================================================
  // Read event header + timestamp; compute time since "start_time_seconds/start_time_ps"
  // ============================================================================
  const auto & eh = event.get<snemo::datamodel::event_header>("EH");
  const auto & timestamp = eh.get_timestamp();

  auto ts_seconds = timestamp.get_seconds();
  auto ts_ps = timestamp.get_picoseconds();

  // Convert (seconds, picoseconds) to absolute picoseconds, then to ns
  const int64_t one_trillion = 1000000000000;
  int64_t current_seconds = ts_seconds - start_time_seconds;
  int64_t current_ps = ts_ps - start_time_ps;
  int64_t current_time = (current_seconds * one_trillion + current_ps);

  // current_time_ns: time elapsed since run start in ns
  double_t current_time_ns = (current_time) * pow(1000, -1);

  // Fill event rate distribution vs seconds since run start
  event_rate_hist->Fill(current_seconds);

  // Flag used to switch resolution models etc. between data and MC
  bool this_is_data = true;


  // ============================================================================
  // Run initialization on first processed event
  //   - Set run start time reference
  //   - Load bad OMs list
  //   - Load neutron background timing list for this run
  //   - Determine stop_time (if known) for this run
  // ============================================================================
  if (event_number == 0) {

    const int run_number = eh.get_id().get_run_number();

    std::cout << "Timestamp: " << ts_seconds << " seconds and " << ts_ps << " picoseconds." << std::endl;

    // Define run start reference
    start_time_seconds = ts_seconds;
    start_time_ps = ts_ps;

    std::cout << "Run number: " << run_number << std::endl;
    std::cout << "Start time: " << start_time_seconds << std::endl;
    std::cout << "Start time ps: " << ts_ps << std::endl;

    run_num = run_number;

    // Convention: run_number == -2 appears to mean "MC" (or non-data)
    if (run_number == -2) {
      this_is_data = false;

      // Print any pre-loaded list of special cut events (if configured)
      std::cout << "cut_events_number: ";
      for (const auto& num : cut_events_number) {
        std::cout << num << " ";
      }
      std::cout << std::endl;
    }

    // Reset stop/start window used to skip events after a target time range
    stop_time = 0;
    start_time = 0;

    // Load dead/bad optical modules (OMs) list for vetoing unusable calorimeter hits
    std::cout << "Loading in bad OM" << std::endl;
    find_dead_OMs(bad_OM_numbers);

    // Load a run-specific list of neutron background event times (+ event numbers)
    find_neutron_bg_event_time(neutron_bg_event_time, neutron_bg_event_num, run_number);

    // For real data runs, fetch the run stop time from an external mapping/table
    if (run_number != -2) {
      std::vector<double> start_stop_vec = find_stop_time(run_number);
      start_time = start_stop_vec.at(0);
      stop_time  = start_stop_vec.at(1);
    }

    std::cout << "Run number: " << run_number << " Using Stop Time: " << stop_time << std::endl;
  }


  // ============================================================================
  // Compute current time stamp in seconds relative to start_time (note: start_time
  // is NOT the same as start_time_seconds; start_time seems like an external run
  // "physics time window" reference).
  // ============================================================================
  int current_time_stamp = ts_seconds - start_time;


  // ============================================================================
  // Stop-time gating: if stop_time is configured and exceeded, skip the rest
  // ============================================================================
  if (stop_time != -10) {
    if (current_time_stamp > stop_time && stop_time != 0) {
      event_number++;
      std::cout << "Event after stop time, skipping rest of file" << std::endl;
      return dpp::base_module::PROCESS_SUCCESS;
    }
  }


  // ============================================================================
  // "Possible neutron background event" tagging:
  // - Compare current event time to known neutron background times for this run.
  // - If within 2,000,000 ns (~2 ms) and not the same event number, flag.
  // ============================================================================
  double_t neutron_event_time = -1;
  bool possible_neutron_event_tag = false;

  for (size_t i = 0; i < neutron_bg_event_time.size(); ++i) {
    double_t event_time = neutron_bg_event_time[i];
    int event_num_ = neutron_bg_event_num[i];
    if (std::abs(event_time - current_time_ns) < 2000000 && event_num_ != event_number) {
      possible_neutron_event_tag = true;
      neutron_event_time = event_time;
      std::cout << "Found possible neutron bg event at time ns: " << current_time_ns << std::endl;
    }
  }


  // ============================================================================
  // Fetch main banks used in this analysis
  // ============================================================================
  const snemo::datamodel::particle_track_data & PTD = event.get<snemo::datamodel::particle_track_data>("PTD");
  const snemo::datamodel::precalibrated_data & pCD = event.get<snemo::datamodel::precalibrated_data>("pCD");


  // ============================================================================
  // Per-track storage vectors assembled from PTD/pCD.
  // These are later accessed by index; index corresponds to "accepted track index".
  // ============================================================================
  std::vector<bool>   energy_unusable_vec;  // true if OM is dead/bad (therefore energy unusable)
  std::vector<double> energy_vec;           // associated calo energy (MeV), or -1 if no/threshold fail
  std::vector<int>    om_num_vec;           // OM number of associated calo hit
  std::vector<double> energy_error_vec;     // sigma(E) (MeV)
  std::vector<double> time_vec;             // associated calo time (ns)
  std::vector<double> time_error_vec;       // sigma(t) (ns)

  vector<int> particle_type;                // (unused in shown snippet)
  vector<double> track_length_vec;          // track length from trajectory shape
  vector<double> vertex_posx_vec;           // vertex x (source foil or reference plane)
  vector<double> vertex_posy_vec;           // vertex y
  vector<double> vertex_posz_vec;           // vertex z
  vector<geomtools::vector_3d> first_direction_vec; // initial direction of track
  vector<bool> selection_unqiue_vec;        // calo-hit uniqueness flag (by energy matching)
  std::vector<std::vector<int>> tracker_cell_nums;  // per-track list of tracker cell IDs (for duplicate fit detection)

  vector<int> geom_id_sum_vec;              // legacy-ish track fingerprint (sum of cell IDs)

  // Each track may have multiple vertices; store them as a list of [x,y,z] vectors
  std::vector<std::vector<std::vector<double>>> particle_verticies_vec;

  // Average anode time for tracker hits in the track (used for grouping)
  vector<double> track_anode_time_vec;

  // Event-level flag: if ANY track is found as a duplicate fit, set false
  bool tracker_hits_unique_event_value = true;

  // Track-level flag set if a track appears to have more than one associated calo
  bool track_has_2_calos = false;


  // ============================================================================
  // Count calorimeter hits in pCD (precalibrated calorimeter hits)
  // Used later for "suppressed calo hits" diagnostic: CD count < pCD count
  // ============================================================================
  int track_counter = 0;
  int pcd_calo_counter = 0;
  int cd_calo_counter = 0;
  bool supressed_calo_hits = false;

  for (const auto & calo_hit : pCD.calorimeter_hits()) {
    pcd_calo_counter += 1;
  }


  // ============================================================================
  // LOOP OVER RECONSTRUCTED PARTICLES/TRACKS IN PTD
  // Build per-track derived quantities and enforce uniqueness conditions.
  // ============================================================================
  for (const datatools::handle<snemo::datamodel::particle_track> & particle : PTD.particles()) {

    std::vector<int> tracker_cell_nums_single_track;

    // Calorimeter hits associated to this track (may be empty or >1 in some cases)
    const auto& calorimeter_hits = particle->get_associated_calorimeter_hits();

    // Trajectory provides geometry, length, and the set of tracker hits used
    const snemo::datamodel::tracker_trajectory &trajectory = particle->get_trajectory();
    const auto& track_length = trajectory.get_pattern().get_shape().get_length();

    // Direction at the beginning of the fit trajectory
    geomtools::vector_3d first_direction = trajectory.get_pattern().get_first_direction();

    track_counter += 1;

    // Retrieve vertices (e.g. source foil vertex) attached to this particle
    const auto &particle_vertices = particle->get_vertices();

    // Defaults used when no valid vertex exists
    double source_x = -1;
    double source_y = -1;
    double source_z = -1;

    std::vector<std::vector<double>> vertex_pos_single_track_vec = {};

    // Defaults for calo quantities if none is linked
    double energy = -1;
    int om_num = -1;
    double energy_error = -1;
    double time = -1;
    double time_error = -1;

    // Placeholder / unused in shown snippet
    std::array<int, 5> SWCR_type = {-1, -1, -1, -1, -1};

    // Compute average anode time across tracker hits belonging to this track
    double average_anode_time = 0;
    int cell_counter = 0;

    // Track uniqueness flag: becomes false if we detect the same tracker-hit set
    bool tracker_hits_unique = true;

    // --------------------------------------------------------------------------
    // Get tracker hits used by the trajectory, and build a unique "track signature"
    // based on the set of tracker cell IDs.
    //
    // Implementation detail:
    //  - For each tracker hit in PTD, follow auxiliary "pCD.parent" to the pCD tracker hit.
    //  - Use its geom_id fields to compute a derived integer ID for the cell.
    //  - Also sum the IDs (geom_id_sum) for a coarse fingerprint (legacy).
    // --------------------------------------------------------------------------
    const auto& tracker_hits_ptd = trajectory.get_cluster().hits();
    int geom_id_sum = 0;

    for (const auto & tracker_hit_ptd : tracker_hits_ptd) {

      // Only use hits that can be mapped back to pCD
      if (tracker_hit_ptd->get_auxiliaries().has_key("pCD.parent")) {

        const int pCD_index = tracker_hit_ptd->get_auxiliaries().fetch_integer("pCD.parent");
        const auto & pcd_tracker_hit = pCD.tracker_hits().at(pCD_index);

        // Decompose geom_id indices used to identify cell
        const auto tracker_geom_id_1 = pcd_tracker_hit->get_geom_id().get(1);
        const auto tracker_geom_id_2 = pcd_tracker_hit->get_geom_id().get(2);
        const auto tracker_geom_id_3 = pcd_tracker_hit->get_geom_id().get(3);

        // Tracker anode time contributes to the track average time
        const auto anode_time_for_track_hit = pcd_tracker_hit->get_anodic_time();

        // Debug print for a specific event
        if (event_number == 34244) {
          std::cout << "Anode time   " << anode_time_for_track_hit << std::endl;
          std::cout << "Tracker anode time counter: " << cell_counter << std::endl;
          std::cout << "current tracker time sum: " << average_anode_time << std::endl;
        }

        average_anode_time += anode_time_for_track_hit;
        cell_counter += 1;

        // Encode the cell ID into a single integer (note: assumes fixed dimensions)
        int tracker_geom_id = tracker_geom_id_1 * 9 * 113 + tracker_geom_id_2 * 9 + tracker_geom_id_3;

        // Store both sum-based fingerprint and explicit list
        geom_id_sum += tracker_geom_id;
        tracker_cell_nums_single_track.push_back(tracker_geom_id);
      }
    }

    // Finalize average anode time if we had at least one cell
    if (average_anode_time > 0) {
      average_anode_time = average_anode_time / cell_counter;
    }


    // --------------------------------------------------------------------------
    // Duplicate track-fit detection:
    // NEW approach: compare the SET of tracker cell IDs against previous tracks.
    // If an identical set is found, treat this track as a duplicate fit.
    // --------------------------------------------------------------------------
    bool found = false;
    std::set<int> single_track_set(tracker_cell_nums_single_track.begin(), tracker_cell_nums_single_track.end());

    for (const auto& cell_vec : tracker_cell_nums) {
      std::set<int> cell_vec_set(cell_vec.begin(), cell_vec.end());
      if (cell_vec_set == single_track_set) {
        found = true;
        break;
      }
    }

    if (found) {
      tracker_hits_unique = false;
      tracker_hits_unique_event_value = false; // propagate up to event-level diagnostic
    }

    // Store track fingerprints for future comparisons
    geom_id_sum_vec.push_back(geom_id_sum);
    tracker_cell_nums.push_back(tracker_cell_nums_single_track);


    // ============================================================================
    // Vertex extraction:
    // Prefer a vertex on the source foil; if none, accept reference source plane.
    // Each accepted vertex position is stored (some tracks may have >1).
    // ============================================================================
    int counter = 0;

    for (datatools::handle<snemo::datamodel::vertex> iVertex : particle_vertices) {
      snemo::datamodel::vertex vtx = iVertex.get();
      if (vtx.is_on_source_foil()) {
        source_x = vtx.get_spot().get_position().x();
        source_y = vtx.get_spot().get_position().y();
        source_z = vtx.get_spot().get_position().z();
        std::vector<double> pos_to_add = {source_x, source_y, source_z};
        vertex_pos_single_track_vec.push_back(pos_to_add);
        counter += 1;
      }
    }

    // Fallback: reference plane if no source-foil vertex found
    if (vertex_pos_single_track_vec.size() == 0) {
      for (datatools::handle<snemo::datamodel::vertex> iVertex : particle_vertices) {
        snemo::datamodel::vertex vtx = iVertex.get();
        if (vtx.is_on_reference_source_plane()) {
          source_x = vtx.get_spot().get_position().x();
          source_y = vtx.get_spot().get_position().y();
          source_z = vtx.get_spot().get_position().z();
          std::vector<double> pos_to_add = {source_x, source_y, source_z};
          vertex_pos_single_track_vec.push_back(pos_to_add);
          counter += 1;
        }
      }
    }


    // ============================================================================
    // Associated calorimeter hit processing:
    // - Use the FIRST associated calo hit as the "track calo"
    // - Detect if multiple associated calo hits exist (flag track_has_2_calos)
    // - Determine OM number and whether that OM is dead/bad
    //
    // Uniqueness here is currently tested by "energy match" against energy_vec
    // (note: float exact equality comparisons can be fragile).
    // ============================================================================
    bool unique = true;
    int counter_calo_hits_assoc = 0;
    bool om_dead;

    if (!calorimeter_hits.empty()) {

      // Extract energy/time from the first associated calibrated calo hit
      energy       = calorimeter_hits[0]->get_energy() / CLHEP::MeV;
      energy_error = calorimeter_hits[0]->get_sigma_energy() / CLHEP::MeV;
      time         = calorimeter_hits[0]->get_time() / CLHEP::ns;
      time_error   = calorimeter_hits[0]->get_sigma_time() / CLHEP::ns;

      // Count number of associated calo hits (to detect ambiguous association)
      for (datatools::handle<snemo::datamodel::calibrated_calorimeter_hit> iCaloHit : calorimeter_hits) {
        counter_calo_hits_assoc += 1;
      }

      if (counter_calo_hits_assoc > 1) {
        track_has_2_calos = true;
      }

      // Identify calo OM ID
      const geomtools::geom_id & calo_geom_id_tracks = calorimeter_hits[0]->get_geom_id();

      // Crude uniqueness test: if any previous track had identical energy, mark non-unique
      for (size_t i = 0; i < energy_vec.size(); ++i) {
        if (energy_vec.at(i) == energy) {
          unique = false;
        }
      }

      // Convert calo geom_id -> OM number, and check whether it is dead
      int OM_num = snemo::datamodel::om_num(calo_geom_id_tracks);
      om_num = OM_num;
      om_dead = is_OM_dead(bad_OM_numbers, OM_num);
    }


    // Apply energy threshold: treat sub-threshold calo as "no associated calo"
    if (energy < 0.35) {
      energy = -1;
    }


    // ============================================================================
    // Persist this track into per-track vectors ONLY IF:
    //  - tracker_hits_unique  (not a duplicate fit), and
    //  - track_has_2_calos==false (avoid multi-calo associated track ambiguity)
    // ============================================================================
    if (tracker_hits_unique && track_has_2_calos == false) {

      energy_unusable_vec.push_back(om_dead);
      energy_vec.push_back(energy);
      om_num_vec.push_back(om_num);
      energy_error_vec.push_back(energy_error);
      time_vec.push_back(time);
      time_error_vec.push_back(time_error);
      track_length_vec.push_back(track_length);
      vertex_posx_vec.push_back(source_x);
      vertex_posy_vec.push_back(source_y);
      vertex_posz_vec.push_back(source_z);
      first_direction_vec.push_back(first_direction);
      particle_verticies_vec.push_back(vertex_pos_single_track_vec);
      track_anode_time_vec.push_back(average_anode_time);

      // Store uniqueness flag (unique calo energy vs other accepted tracks)
      if (unique) {
        selection_unqiue_vec.push_back(true);
      } else {
        selection_unqiue_vec.push_back(false);
      }
    } else {
      // Track rejected due to duplicates or multi-calo association
    }

  } // end loop over PTD particles/tracks


  // ============================================================================
  // Build "full calo hit list" from CD bank
  // - Used to form gamma tags: calo hits that are NOT associated to tracks
  // - Requires CD bank existence
  // ============================================================================
  std::vector<double> energy_vec_full;
  std::vector<double> time_vec_full;
  std::vector<std::array<int, 4>> SWCR_vector;

  if (!event.has("CD")) {
    return dpp::base_module::PROCESS_SUCCESS;
  }

  const snemo::datamodel::calibrated_data & CD = event.get<snemo::datamodel::calibrated_data>("CD");

  // Count CD calo hits and fill inclusive histograms, excluding dead OMs and thresholding
  cd_calo_counter = 0;
  double energy_sum_event_calo = 0;

  for (const auto & calo_hit : CD.calorimeter_hits()) {

    cd_calo_counter += 1;

    const geomtools::geom_id & calo_geom_id = calo_hit->get_geom_id();
    int OM_num_check = snemo::datamodel::om_num(calo_geom_id);

    // Placeholder SWCR array (not used in current snippet)
    std::array<int, 4> SWCR = {-1, -1, -1, -1};

    // Only fill these inclusive histograms for "good" OMs and above threshold energy
    if (is_OM_dead(bad_OM_numbers, OM_num_check) == false && calo_hit->get_energy() > 0.35) {
      all_calo_hits_energy->Fill(calo_hit->get_energy());
      if (possible_neutron_event_tag == true) {
        all_calo_hits_energy_before_neutron->Fill(calo_hit->get_energy());
      }
      energy_sum_event_calo += calo_hit->get_energy();
    }

    // Convert to analysis units
    const double calo_time_ns = calo_hit->get_time() / CLHEP::ns;
    const double calo_energy_mev = calo_hit->get_energy() / CLHEP::MeV;

    // Build a "unique calo hits" list (again via energy equality)
    bool unique = true;
    for (size_t i = 0; i < energy_vec_full.size(); ++i) {
      if (energy_vec_full.at(i) == calo_energy_mev) {
        unique = false;
      }
    }

    // Add only unique, above-threshold hits
    if (unique && calo_energy_mev > 0.35) {
      energy_vec_full.push_back(calo_energy_mev);
      time_vec_full.push_back(calo_time_ns);
      SWCR_vector.push_back(SWCR);
    }
  }

  // Event-level calorimeter energy sum distributions
  all_calo_hits_average_energy_per_event->Fill(energy_sum_event_calo);
  if (possible_neutron_event_tag == true) {
    all_calo_hits_average_energy_per_event_before_neutron->Fill(energy_sum_event_calo);
  }

  // Diagnostic: if fewer calo hits survive into CD vs pCD, we mark "suppressed" calos
  if (cd_calo_counter < pcd_calo_counter) {
    supressed_calo_hits = true;
  }


  // ============================================================================
  // Gamma tagging:
  // - gamma_tag_* vectors contain calo hits present in CD but NOT matched to tracks
  //   according to energy matching between energy_vec_full and energy_vec.
  // ============================================================================
  std::vector<double> gamma_tag_energy;
  std::vector<double> gamma_tag_time;

  for (size_t i = 0; i < energy_vec_full.size(); i++) {
    bool no_match = true;
    for (size_t j = 0; j < energy_vec.size(); j++) {
      if (energy_vec_full.at(i) == energy_vec.at(j)) {
        no_match = false;
        break;
      }
    }

    // If it's not one of our track-associated calo hits, treat it as a gamma tag
    if (no_match) {
      gamma_tag_energy.push_back(energy_vec_full.at(i));
      gamma_tag_time.push_back(time_vec_full.at(i));
    }
  }


  // ============================================================================
  // Fill distribution of anode time offsets relative to the first accepted track
  // ============================================================================
  for (size_t i = 0; i < track_anode_time_vec.size(); ++i) {
    average_anode_times->Fill(track_anode_time_vec.at(i) - track_anode_time_vec.at(0));
  }


  // ============================================================================
  // Split tracks into "independent events" (groups) based on tracker anode time.
  //
  // Strategy:
  //   1) Create an array of (anode_time, original_index) pairs
  //   2) Sort by time
  //   3) Walk sorted list and cluster into groups whenever time gap < 10000
  //      (units appear to be ns for the anode time variable)
  //
  // grouped_events: vector of groups; each group holds ORIGINAL indices for vector lookup.
  // ============================================================================
  std::vector<TimeIndex> sorted_indices;
  sorted_indices.reserve(track_anode_time_vec.size());

  for (size_t i = 0; i < track_anode_time_vec.size(); ++i) {
    sorted_indices.push_back({ track_anode_time_vec[i], i });
  }

  std::sort(sorted_indices.begin(), sorted_indices.end(),
    [](const TimeIndex& a, const TimeIndex& b) {
      return a.time < b.time;
    }
  );

  std::vector<std::vector<size_t>> grouped_events;

  if (!sorted_indices.empty()) {

    std::vector<size_t> current_group;
    current_group.push_back(sorted_indices[0].original_index);

    for (size_t i = 1; i < sorted_indices.size(); ++i) {

      double current_time = sorted_indices[i].time;
      double prev_time    = sorted_indices[i - 1].time;

      // Grouping threshold: if time gap is small, treat as same physical event group
      if ((current_time - prev_time) < 10000) {
        current_group.push_back(sorted_indices[i].original_index);
      } else {
        grouped_events.push_back(current_group);
        current_group.clear();
        current_group.push_back(sorted_indices[i].original_index);
      }
    }

    // Save final group
    grouped_events.push_back(current_group);
  }


  // ============================================================================
  // Loop over each clustered group and perform selections by group size
  // ============================================================================
  for (size_t grouped_event_number = 0; grouped_event_number < grouped_events.size(); ++grouped_event_number) {

    const auto& group = grouped_events[grouped_event_number];

    // Count tracks per group (diagnostic distributions)
    bool assoc_calo = true;
    tracks_per_event_hist->Fill(group.size(), 1);

    // Determine whether all tracks in this group have associated calo hits (energy != -1)
    for (int b = 0; b < group.size(); b++) {
      if (energy_vec.at(group.at(b)) == -1) {
        assoc_calo = false;
      }
    }

    if (assoc_calo == true) {
      tracks_per_event_with_all_assoc_calo_hist->Fill(group.size(), 1);
    } else {
      tracks_per_event_with_partial_assoc_calo_hist->Fill(group.size(), 1);
    }


    // ==========================================================================
    // CASE A: 1-track events with an associated calo hit
    // - Compute gamma-tag multiplicity related to the track time
    // - Fill energy spectra, including "with gamma" summed energy
    // ==========================================================================
    if (group.size() == 1 && energy_vec[group.at(0)] != -1) {

      if (energy_unusable_vec[group.at(0)] == false) {

        double energy_hit_1_1_track = energy_vec.at(group.at(0));
        double time_hit_1_1_track   = time_vec.at(group.at(0));

        // Count "related" gamma tags using check_gamma_tag timing logic
        int counter_number_dependant_gamma_tags_track_1 = 0;
        std::vector<int> vector_indices_of_gamma_tag_track_1;

        int gamma_tags_track_1 = gamma_tag_energy.size();
        for (int c = 0; c < gamma_tag_energy.size(); c++) {
          if (check_gamma_tag(gamma_tag_time.at(c), time_hit_1_1_track) == false) {
            counter_number_dependant_gamma_tags_track_1 += 1;
            vector_indices_of_gamma_tag_track_1.push_back(c);
          }
        }

        int real_gamma_tags_track_1 = counter_number_dependant_gamma_tags_track_1;

        double sum_1_track_gamma_energy = 0;

        // Base 1-track energy spectrum
        energy_one_track_events->Fill(energy_hit_1_1_track);

        // If gamma tags are found, also fill split spectrum and summed energy spectrum
        for (int i = 0; i < real_gamma_tags_track_1; i++) {
          energy_gamma_one_track_events_split->Fill(energy_hit_1_1_track);
          sum_1_track_gamma_energy += gamma_tag_energy.at(vector_indices_of_gamma_tag_track_1.at(i));
        }

        // Add electron energy to total
        sum_1_track_gamma_energy += energy_hit_1_1_track;
        energy_gamma_one_track_events_full->Fill(sum_1_track_gamma_energy);

        // Explicit multiplicity-dependent fills
        if (real_gamma_tags_track_1 == 0) {
          energy_one_track_events_no_gamma->Fill(energy_hit_1_1_track);
        }

        if (real_gamma_tags_track_1 == 1) {
          energy_gamma_one_track_events_1_gamma->Fill(gamma_tag_energy.at(vector_indices_of_gamma_tag_track_1.at(0)));
        }

      }
    }




    // ==========================================================================
    // CASE D: 2-track events with both tracks having associated calo hits
    // This is the primary "beta-beta" like selection path.
    // ==========================================================================
    if (group.size() == 2 && energy_vec[group.at(0)] != -1 && energy_vec[group.at(1)] != -1) {

      // Reject events where either track's associated OM is dead/bad
      bool are_OMs_bad = false;
      if (energy_unusable_vec[group.at(0)] == true || energy_unusable_vec[group.at(1)] == true) {
        are_OMs_bad = true;
      }

      // Require both tracks to have "unique" associated calo hits (no shared/duplicated match)
      if (selection_unqiue_vec.at(group.at(1)) == true && selection_unqiue_vec.at(group.at(0)) == true) {

        // ----------------------------------------------------------------------
        // Basic 2-track derived quantities
        // ----------------------------------------------------------------------
        double bb_en = energy_vec.at(group.at(0)) + energy_vec.at(group.at(1));

        double energy_hit_1 = energy_vec.at(group.at(0));
        double energy_hit_2 = energy_vec.at(group.at(1));

        int om1 = om_num_vec.at(group.at(0));
        int om2 = om_num_vec.at(group.at(1));

        // OM side is derived from om_gid(om).get(1)
        int om1_side = snemo::datamodel::om_gid(om1).get(1);
        int om2_side = snemo::datamodel::om_gid(om2).get(1);

        // Average and difference of calo times between the two tracks
        double bbtavg = (time_vec.at(group.at(0)) + time_vec.at(group.at(1))) * 0.5;
        double bbtdif = time_vec.at(group.at(1)) - time_vec.at(group.at(0));

        // Absolute (run) time for this bb event (avg calo time + event timestamp)
        double_t bbtavg_full_ns = (time_vec.at(group.at(0)) + time_vec.at(group.at(1))) * 0.5 + current_time_ns;

        bb_energy->Fill(bb_en, 1);

        // Log high-energy events as potential muons
        if (bb_en > 15) {
          log_file << "muon: " << event_number << " Energy: " << bb_en << " MeV" << std::endl;
        }

        // If event is close in time BEFORE a known neutron-event time, fill dedicated hist
        if (abs(bbtavg_full_ns - neutron_event_time) < 2000000 && bbtavg_full_ns < neutron_event_time) {
          bb_energy_before_neutron->Fill(bb_en, 1);
        }


        // ----------------------------------------------------------------------
        // Count related gamma tags to this bb candidate (timing-based)
        // ----------------------------------------------------------------------
        int counter_number_dependant_gamma_tags = 0;
        std::vector<int> vector_indices_of_gamma_tag;

        int gamma_tags = gamma_tag_energy.size();
        for (int c = 0; c < gamma_tag_energy.size(); c++) {
          if (check_gamma_tag(gamma_tag_time.at(c), bbtavg) == false) {
            counter_number_dependant_gamma_tags += 1;
            vector_indices_of_gamma_tag.push_back(c);
          }
        }
        int real_gamma_tags = counter_number_dependant_gamma_tags;


        // ----------------------------------------------------------------------
        // Vertex consistency between the two tracks:
        // - Compare all vertex combinations between the two tracks
        // - Compute sqrt( (Δy)^2 + (Δz)^2 ) and require < 100 (mm) for acceptance
        // - Also compute an averaged "true" vertex position (y,z)
        // ----------------------------------------------------------------------
        bool vertex_within_bounds = false;
        double difference = 1000000;
        double vertex_true_x = 0;
        double vertex_true_y = 0;

        for (size_t m = 0; m < group.size(); ++m) {
          for (size_t n = m + 1; n < group.size(); ++n) {
            size_t idx_i = group.at(m);
            size_t idx_j = group.at(n);
            for (const auto& pos_i : particle_verticies_vec.at(idx_i)) {
              for (const auto& pos_j : particle_verticies_vec.at(idx_j)) {
                difference = std::sqrt(
                  std::pow(pos_i[1] - pos_j[1], 2) +
                  std::pow(pos_i[2] - pos_j[2], 2)
                );
                if (difference < 100) {
                  vertex_within_bounds = true;
                  vertex_true_x = (pos_i[1] + pos_j[1]) * 0.5;
                  vertex_true_y = (pos_i[2] + pos_j[2]) * 0.5;
                }
              }
            }
          }
        }

        // Diagnostic histogram of vertex distance
        vertex_distance_hist->Fill(difference, 1);


        // ----------------------------------------------------------------------
        // Apply vertex cut before proceeding with bb selection
        // ----------------------------------------------------------------------
        if (vertex_within_bounds == true) {

          // ================================================================
          // Delayed alpha search:
          // - Check subsequent time groups for tracks near the reconstructed vertex
          // - If a later track appears within 500 mm and delayed by > 20000 ns,
          //   mark as delayed alpha and reject.
          // ================================================================
          difference = 1000000;
          bool delayed_alpha = false;
          double delayed_alpha_time_difference = 10000000;

          for (size_t g = grouped_event_number + 1; g < grouped_events.size(); ++g) {
            const auto& next_group = grouped_events[g];

            for (size_t m = 0; m < next_group.size(); ++m) {
              size_t idx = next_group.at(m);

              for (const auto& pos : particle_verticies_vec.at(idx)) {
                difference = std::sqrt(
                  std::pow(pos[1] - vertex_true_x, 2) +
                  std::pow(pos[2] - vertex_true_y, 2)
                );

                delayed_alpha_time_difference = track_anode_time_vec.at(idx) - bbtavg;

                if (difference < 500 && delayed_alpha_time_difference > 20000) {
                  delayed_alpha = true;
                  break;
                }
              }

              if (delayed_alpha) break;
            }

            if (delayed_alpha) break;
          }

          if (delayed_alpha == true) {
            std::cout << "DELAYED ALPHA in event: " << event_number << std::endl;
            std::cout << "Time difference: " << delayed_alpha_time_difference << " ns" << std::endl;
            std::cout << "Vertex distance: " << difference << " mm" << std::endl;
          }


          // --------------------------------------------------------------------
          // Only proceed if no delayed-alpha signature
          // --------------------------------------------------------------------
          if (delayed_alpha == false) {

            // ================================================================
            // PEXT/PINT-like time-of-flight consistency calculations
            // ================================================================
            double E[2];
            double ESigma[2];
            double l[2];
            double tExp[2];
            double tExpSigma[2];
            double beta[2];
            double tTOF[2];
            double sigmaTot[2];

            for (int i = 0; i < 2; i++) {
              E[i]          = energy_vec.at(group.at(i));
              ESigma[i]     = getSigmaEnergy(energy_vec.at(group.at(i)), this_is_data);
              l[i]          = track_length_vec.at(group.at(i));
              tExp[i]       = time_vec.at(group.at(i));
              tExpSigma[i]  = getSigmaTime(energy_vec.at(group.at(i)), this_is_data);

              beta[i]       = get_beta(E[i]);
              tTOF[i]       = get_tTOF(l[i], beta[i]);
              sigmaTot[i]   = get_sigmaTot(tTOF[i], tExpSigma[i], E[i], ESigma[i]);
            }

            // Compute chi2 under internal/external hypotheses
            double chi2int = get_chi2_int(tExp, l, beta, sigmaTot);
            double Pint = TMath::Prob(chi2int, 1);

            double chi2ext = get_chi2_ext(tExp, l, beta, sigmaTot);
            double Pext = TMath::Prob(chi2ext, 1);


            // Basic diagnostic correlations
            track_length_vs_delta_t->Fill(bbtdif, l[0] + l[1], 1);
            tof_vs_delta_t->Fill(bbtdif, tTOF[0], 1);
            tof_vs_delta_t->Fill(bbtdif, tTOF[1], 1);
            beta_vs_delta_t->Fill(bbtdif, beta[0], 1);
            beta_vs_delta_t->Fill(bbtdif, beta[1], 1);


            // ================================================================
            // Compute delta_text and delta_tint using a time ordering heuristic
            // ================================================================
            double delta_text;
            double delta_tint;

            double timevalue1 = time_vec.at(0);
            double timevalue2 = time_vec.at(1);
            bool normal_order;

            if (timevalue1 >= timevalue2) {
              normal_order = false;
            } else if (timevalue2 > timevalue1) {
              normal_order = true;
            }

            if (normal_order == true) {
              delta_text = (tTOF[1] + tTOF[0]) - ((time_vec.at(group.at(1)) - time_vec.at(group.at(0))));
              delta_tint = (tTOF[1] - tTOF[0]) - ((time_vec.at(group.at(1)) - time_vec.at(group.at(0))));
            } else {
              delta_text = (tTOF[0] + tTOF[1]) - ((time_vec.at(group.at(0)) - time_vec.at(group.at(1))));
              delta_tint = -((tTOF[0] - tTOF[1]) - ((time_vec.at(group.at(0)) - time_vec.at(group.at(1)))));
            }

            delta_the_exp_ext->Fill(tTOF[1] + tTOF[0], bbtdif, 1);
            delta_the_exp_int->Fill(tTOF[1] - tTOF[0], bbtdif, 1);

            // Fill TOF discriminator distributions
            delta_text_hist->Fill(delta_text, 1);
            delta_tint_hist->Fill(delta_tint, 1);
            internal_external_basic_plots->Fill(delta_tint, delta_text, 1);

            Pext_hist->Fill(Pext);
            Pint_hist->Fill(Pint);

            Pint_Pext_hist->Fill(Pint, Pext);
            Pint_deltat_hist->Fill(Pint, time_vec.at(group.at(0)) - time_vec.at(group.at(1)));
            Pext_deltat_hist->Fill(Pext, time_vec.at(group.at(0)) - time_vec.at(group.at(1)));
            bb_pext_hist->Fill(Pext, bb_en, 1);

            bb_energy_vertex_cut->Fill(bb_en, 1);

            if (abs(bbtavg_full_ns - neutron_event_time) < 2000000 && bbtavg_full_ns < neutron_event_time) {
              bb_energy_vertex_cut_before_neutron->Fill(bb_en, 1);
            }

            // Per-OM spectra
            if (om1 > 0) {
              om_bb_spec_hists[om1]->Fill(energy_hit_1, 1);
            }
            if (om2 > 0) {
              om_bb_spec_hists[om2]->Fill(energy_hit_2, 1);
            }


            // ================================================================
            // Simple "box" cuts for internal/external classification using deltas
            // (Used as flags; separate from Pint/Pext probabilities)
            // ================================================================
            bool internal_event = false;
            bool external_event = false;

            if (delta_text < 5 && delta_text > 1.5 && delta_tint > -1.2 && delta_tint < 1.2) {
              internal_event = true;
            }
            if (internal_event == false && delta_text < 1.2 && delta_text > -6) {
              external_event = true;
            }


            // ================================================================
            // Gamma-tag==0 diagnostic fills (before further cuts)
            // ================================================================
            if (real_gamma_tags == 0) {
              bb_time_vertex_gamma_tag_0_cut->Fill(bbtdif, 1);
              bb_energy_time_2D_vertex_cut->Fill(bbtdif, bb_en, 1);
              bb_energy_PEXT_PINT_3D_vertex_cut->Fill(bb_en, Pext, Pint, 1);
            }

            // Example "basic internal cut" using internal_event flag
            if (internal_event == true && are_OMs_bad == false && real_gamma_tags == 0) {
              bb_energy_vertex_gamma_tag_0_intBASIC_cut->Fill(bb_en, 1);
            }


            // ================================================================
            // INTERNAL-LIKE SELECTION REGION
            // In this code: approximated by |Δt| < 1.5 (bbtdif), not strictly Pint/Pext
            // ================================================================
            if (abs(bbtdif) < 1.5) {

              bb_energy_vertex_int_BADom_BADg_cut->Fill(bb_en, 1);

              // Plots that ignore "real gamma" counting and OM quality cuts
              if (gamma_tag_energy.size() == 0) {
                bb_energy_vertex_gamma_tag_0_int_BADom_BADg_cut->Fill(bb_en, 1);
              }
              if (real_gamma_tags == 0) {
                bb_energy_vertex_gamma_tag_0_int_BADom_cut->Fill(bb_en, 1);
              }

              // Apply bad-OM rejection
              if (are_OMs_bad == false) {

                bb_energy_vertex_int_cut->Fill(bb_en, 1);

                // Apply gamma-tag=0 selection
                if (real_gamma_tags == 0) {

                  // If there were gamma tags but none are "real" by check_gamma_tag, plot time offsets
                  if (gamma_tag_energy.size() != 0) {
                    for (int w = 0; w < gamma_tag_energy.size(); w++) {
                      gamma_tag_time_no_real_gamma_int->Fill(gamma_tag_time.at(w) - bbtavg, 1);
                    }
                  }

                  bb_energy_vertex_gamma_tag_0_int_cut->Fill(bb_en, 1);

                  // Geometry-split internal spectra
                  if (om1_side == 0 && om2_side == 0) {
                    bb_energy_vertex_int_it_it_cut->Fill(bb_en, 1);
                  }
                  if (om1_side == 1 && om2_side == 1) {
                    bb_energy_vertex_int_fr_fr_cut->Fill(bb_en, 1);
                  }
                  if (om1_side = !om2_side) {
                    bb_energy_vertex_int_fr_it_cut->Fill(bb_en, 1);
                  }

                  // Log kept internal candidates
                  log_file << event_number << std::endl;


                  // ============================================================
                  // EE_INT extractor tree fill: store final selected internal event
                  // ============================================================
                  run_num_eeintroot        = run_num;
                  event_num_eeintroot      = event_number;
                  group_num_eeintroot      = grouped_event_number;
                  event_time_eeintroot     = current_time_ns;

                  track_1_length_eeintroot = track_length_vec.at(group.at(0));
                  track_2_length_eeintroot = track_length_vec.at(group.at(1));
                  vertex_pos_eeintroot     = {vertex_true_x, vertex_true_y};

                  om1_num_eeintroot        = om1;
                  om2_num_eeintroot        = om2;

                  om_time_1_eeintroot      = time_vec.at(group.at(0));
                  om_time_2_eeintroot      = time_vec.at(group.at(1));

                  bb_en_eeintroot          = bb_en;
                  om1_en_eeintroot         = energy_vec.at(group.at(0));
                  om2_en_eeintroot         = energy_vec.at(group.at(1));

                  ee_int_tree->Fill();

                  std::cout << "********************************[ee_int] final entries = " << ee_int_tree->GetEntries() << "\n" << std::endl;


                  // Additional cut: both calo energies > 300 keV
                  if (energy_vec.at(0) > 0.3 && energy_vec.at(1) > 0.3) {
                    bb_energy_vertex_gamma_tag_0_int_300mincalo_cut->Fill(bb_en, 1);

                    // Additional diagnostic cut: ensure no "suppressed" calo hits
                    if (supressed_calo_hits == false) {
                      bb_energy_vertex_gamma_tag_0_int_300mincalo_noptdcalos_cut->Fill(bb_en, 1);
                    }
                  }
                }

                // Gamma-tag==1 internal case
                if (real_gamma_tags == 1) {
                  gamma_tag_vertex_gamma_tag_1_int_cut->Fill(gamma_tag_energy.at(vector_indices_of_gamma_tag.at(0)), 1);
                  bb_energy_vertex_gamma_tag_1_int_cut->Fill(bb_en, 1);

                  // Pair-production-like timing requirement: gamma occurs after both electron times
                  if (gamma_tag_time.at(vector_indices_of_gamma_tag.at(0)) > time_vec.at(group.at(0))
                      && gamma_tag_time.at(vector_indices_of_gamma_tag.at(0)) > time_vec.at(group.at(1)))
                  {
                    gamma_tag_vertex_gamma_tag_1_int_epair_cut->Fill(gamma_tag_energy.at(vector_indices_of_gamma_tag.at(0)), 1);
                    if (gamma_tag_energy.at(vector_indices_of_gamma_tag.at(0)) < 0.511) {
                      bb_energy_vertex_gamma_tag_1_int_epair_cut->Fill(bb_en, 1);
                    }
                  }
                }

                // Verbose printout for selected gamma-tag==0 internal candidates
                if (real_gamma_tags == 0) {

                  std::cout << "----------------------event_number: " << event_number << "-----------------------" << std::endl;
                  std::cout << "=== EVENT GROUP " << grouped_event_number + 1 << " ===" << std::endl;
                  std::cout << "Found " << grouped_events.size() << " independent events.\n" << std::endl;

                  std::cout << "Gamma tag: " << std::endl;
                  for (size_t i = 0; i < gamma_tag_time.size(); ++i) {
                    std::cout << "--GAMMA-- " << i << std::endl;
                    std::cout << "time: " << gamma_tag_time[i] << std::endl;
                    std::cout << " energy: " << gamma_tag_energy[i] << std::endl;
                  }
                  std::cout << std::endl;

                  std::cout << "Associated hit " << std::endl;
                  for (size_t i = 0; i < group.size(); ++i) {
                    std::cout << "--TRACK-- " << i << std::endl;
                    std::cout << "time: " << time_vec[group.at(i)] << std::endl;
                    std::cout << "energy: " << energy_vec[group.at(i)] << std::endl;
                    std::cout << "track_length: " << track_length_vec[group.at(i)] << std::endl;
                    std::cout << "vertex_pos: (" << vertex_posx_vec[group.at(i)] << ", " << vertex_posy_vec[group.at(i)] << ", " << vertex_posz_vec[group.at(i)] << ") " << std::endl;
                    std::cout << "first_direction: (" << first_direction_vec[group.at(i)].x() << ", " << first_direction_vec[group.at(i)].y() << ", " << first_direction_vec[group.at(i)].z() << ") " << std::endl;
                    std::cout << "Pext = " << Pext << std::endl;
                    std::cout << "Pint = " << Pint << std::endl;
                    std::cout << "difference = " << difference << std::endl;
                    std::cout << "Tracks didnt had multi-fit: " << tracker_hits_unique_event_value << std::endl;
                    std::cout << "One of the tracks has more than 1 hit: " << track_has_2_calos << std::endl;
                    std::cout << "surpressed calo hits " << supressed_calo_hits << std::endl;

                    std::cout << "current time ns : " << current_time_ns << " ns" << std::endl;
                    std::cout << "bb event time full :     " << bbtavg_full_ns << " ns" << std::endl;
                    std::cout << "bb_avg time ******: " << bbtavg_full_ns << std::endl;
                  }

                  std::cout << std::endl;
                }
              }
            } // END OF INTERNAL EVENT CUT

          }   // end delayed_alpha==false
        }     // end vertex cut
      }       // end unique calo hit associated
    }         // end 2-track group case

  } // end loop over grouped events


  // ============================================================================
  // Finalize event
  // ============================================================================
  event_number++;
  return dpp::base_module::PROCESS_SUCCESS;
}
