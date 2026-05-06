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
#include <vector>
#include <string>
#include "TLatex.h"
#include "TVector3.h"
#include <set>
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
#include <bayeux/mctools/simulated_data.h>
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

  bool muon_veto;
  double_t muon_veto_time_ns;

  std::vector<int> bad_OM_numbers;

  TFile *save_file;
  int run_num;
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

  TH1* energy_three_track_events_3_tags;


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
  TH1* all_calo_hits_after_muon;
  TH1* bb_ext_after_muon;
  TH1* bb_int_after_muon;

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

  TH1* bb_energy_vertex_gamma_tag_1_int_epair_cut_it_it_truth_pp;
  TH1* bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_it_truth_pp;
  TH1* bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_fr_truth_pp;
  TH1* bb_energy_vertex_gamma_tag_0_int_pptruth_cut;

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
  TH1* gamma_tag_1_time_bbavg_vertex_gamma_tag_1_ext_cut_fake;
  TH1* gamma_tag_1_time_bbavg_vertex_gamma_tag_n_ext_cut_fake;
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
  TH1* gamma_tag_1_gamma_neutron_BG_5_6_timecut;
  TH1* gamma_tag_gamma_BG_35_45;
  TH1* gamma_tag_1_gamma_gamma_BG_35_45;


  //GAMMA TIMING PLOTS 
  TH2* gamma_tag_1_gamma_neutron_BG_5_6_time_vs_energy;
  TH2* gamma_tag_vertex_gamma_tag_1_int_cut_energy_vs_time;
  TH2* energy_four_track_pp_events_energy_vs_time;
  TH2* energy_three_track_pp_events_energy_vs_time;

  //NEW PLOTS
  TH2* gamma_tag_1_time_bbavg_vertex_gamma_tag_1_ext_cut_fake_vs_bb_en;
  TH2* gamma_tag_1_time_bbavg_vertex_gamma_tag_n_ext_cut_fake_vs_bb_en;
  TH2* gamma_tag_1_time_bbavg_vertex_gamma_tag_1_ext_cut_fake_vs_gamma_en;
  TH2* gamma_tag_1_time_bbavg_vertex_gamma_tag_n_ext_cut_fake_vs_gamma_en;

  TH2* bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_it_vs_gamma_side;

  TH1* bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_it;
  TH1* bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_fr;
  TH1* bb_energy_vertex_gamma_tag_1_int_epair_cut_it_it;

  TH2* gamma_tag_vertex_gamma_tag_1_int_cut_energy_vs_time_fr_it;
  TH2* gamma_tag_vertex_gamma_tag_1_int_cut_energy_vs_time_fr_fr;
  TH2* gamma_tag_vertex_gamma_tag_1_int_cut_energy_vs_time_it_it;

  int counter_tracks_per_event[16] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
  
// Function to sort two vectors (time and energy) based on the time vector

bool is_OM_dead(std::vector<int> bad_OM_numbers, int om_number) {
    return std::find(bad_OM_numbers.begin(), bad_OM_numbers.end(), om_number) != bad_OM_numbers.end();
}





void find_dead_OMs(std::vector<int> &bad_OM_numbers) {
    std::string files[] = {
        "/sps/nemo/scratch/spratt/Falaise_testing/simulations/simulation_code_final/data/new_processing/dead_om_files/phase3.txt",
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
    std::string deadOMsFile = "/sps/nemo/scratch/spratt/processed_data/"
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




std::vector<double> find_stop_time(int true_run_number)
{
    const std::vector<std::string> stopTimesFiles = {
        "/sps/nemo/snemo/snemo_data/reco_data/UDD_betabeta_v1.list",
        "/sps/nemo/snemo/snemo_data/reco_data/UDD_betabeta_v2.list",
        "/sps/nemo/snemo/snemo_data/reco_data/UDD_betabeta_v2.update"
    };

    double startTime = 0;
    double stopTime  = -10;
    std::string line;

    for (const auto& path : stopTimesFiles) {
        std::ifstream in(path);
        if (!in) {
            std::cerr << "Error: Could not open stop times file " << path << "\n";
            continue;
        }

        while (std::getline(in, line)) {
            if (line.empty() || line[0] == '#') continue;

            std::istringstream iss(line);
            int runNumber = -1;
            double fileStartTime = 0.0, duration = 0.0, fileStopTime = 0.0;

            if (!(iss >> runNumber >> fileStartTime >> duration >> fileStopTime)) {
                continue; // malformed line
            }

            if (runNumber == true_run_number) {
                startTime = fileStartTime;
                stopTime  = fileStopTime;
                break; // found in this file
            }
        }

        if (stopTime > 0.0) break; // found in some file
    }

    if (stopTime < 0.0) {
        std::cerr << "Error: No matching run number found in stop times files\n";
    }

    std::cout << "Found stop time: " << stopTime
              << " and start time: " << startTime
              << " for run number: " << true_run_number << "\n";

    return {startTime, stopTime};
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


muon_veto = false;
muon_veto_time_ns = -1;

log_file.open("2nu_plot_events_jan2026.txt");
gamma_event_time={0};
stop_time=0;
start_time_ns=0;
start_time_seconds=0;
start_time_ps=0;

bad_OM_numbers = {-1};

neutron_bg_event_time={};
neutron_bg_event_num={};
cut_events_number={};


save_file = new TFile("analysis_output_jan_2026.root", "RECREATE");
run_num=-1;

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

all_calo_hits_after_muon  = new TH1F("all_calo_hits_after_muon", "all_calo_hits_after_muon", 5000, 0, 50);
bb_ext_after_muon  = new TH1F("bb_ext_after_muon", "bb_ext_after_muon", 5000, 0, 50);
bb_int_after_muon  = new TH1F("bb_int_after_muon", "bb_int_after_muon", 5000, 0, 50);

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

energy_three_track_events_3_tags = new TH1F("energy_three_track_events_3_tags", "energy_three_track_events_3_tags", 5000, 0, 50);

event_rate_hist = new TH1F("event_rate_hist", "event_rate_hist", 600, 0, 36000);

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
gamma_tag_1_time_bbavg_vertex_gamma_tag_1_ext_cut_fake = new TH1F("gamma_tag_1_time_bbavg_vertex_gamma_tag_1_ext_cut_fake", "gamma_tag_1_time_bbavg_vertex_gamma_tag_1_ext_cut_fake", 100000, -2e6, 2e6);
gamma_tag_1_time_bbavg_vertex_gamma_tag_n_ext_cut_fake = new TH1F("gamma_tag_1_time_bbavg_vertex_gamma_tag_n_ext_cut_fake", "gamma_tag_1_time_bbavg_vertex_gamma_tag_n_ext_cut_fake", 100000, -2e6, 2e6);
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

bb_energy_vertex_gamma_tag_1_int_epair_cut_it_it_truth_pp = new TH1F("bb_energy_vertex_gamma_tag_1_int_epair_cut_it_it_truth_pp", "bb_energy_vertex_gamma_tag_1_int_epair_cut_it_it_truth_pp",5000, 0, 50);
bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_it_truth_pp = new TH1F("bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_it_truth_pp", "bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_it_truth_pp",5000, 0, 50);
bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_fr_truth_pp = new TH1F("bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_fr_truth_pp", "bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_fr_truth_pp",5000, 0, 50);
bb_energy_vertex_gamma_tag_0_int_pptruth_cut = new TH1F("bb_energy_vertex_gamma_tag_0_int_pptruth_cut", "bb_energy_vertex_gamma_tag_0_int_pptruth_cut",5000, 0, 50);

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
gamma_tag_1_gamma_neutron_BG_5_6_timecut = new TH1F("gamma_tag_1_gamma_neutron_BG_5_6_timecut", "gamma_tag_1_gamma_neutron_BG_5_6_timecut", 5000, 0, 50);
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

//TIMING PLOTS FOR PP
gamma_tag_1_gamma_neutron_BG_5_6_time_vs_energy = new TH2F("gamma_tag_1_gamma_neutron_BG_5_6_time_vs_energy", "gamma_tag_1_gamma_neutron_BG_5_6_time_vs_energy", 1000, 0, 10, 100, -25, 25);
gamma_tag_vertex_gamma_tag_1_int_cut_energy_vs_time = new TH2F("gamma_tag_vertex_gamma_tag_1_int_cut_energy_vs_time", "gamma_tag_vertex_gamma_tag_1_int_cut_energy_vs_time", 1000, 0, 10, 100, -25, 25);
energy_four_track_pp_events_energy_vs_time = new TH2F("energy_four_track_pp_events_energy_vs_time", "energy_four_track_pp_events_energy_vs_time", 1000, 0, 10, 200, -100, 100);
energy_three_track_pp_events_energy_vs_time = new TH2F("energy_three_track_pp_events_energy_vs_time", "energy_three_track_pp_events_energy_vs_time", 1000, 0, 10, 100, -25, 25);


gamma_tag_1_time_bbavg_vertex_gamma_tag_1_ext_cut_fake_vs_bb_en = new TH2F("gamma_tag_1_time_bbavg_vertex_gamma_tag_1_ext_cut_fake_vs_bb_en", "gamma_tag_1_time_bbavg_vertex_gamma_tag_1_ext_cut_fake_vs_bb_en", 2000, -4e5, 4e5, 1000,0,10);
gamma_tag_1_time_bbavg_vertex_gamma_tag_n_ext_cut_fake_vs_bb_en = new TH2F("gamma_tag_1_time_bbavg_vertex_gamma_tag_n_ext_cut_fake_vs_bb_en", "gamma_tag_1_time_bbavg_vertex_gamma_tag_n_ext_cut_fake_vs_bb_en", 2000, -4e5, 4e5, 1000,0,10);
gamma_tag_1_time_bbavg_vertex_gamma_tag_1_ext_cut_fake_vs_gamma_en = new TH2F("gamma_tag_1_time_bbavg_vertex_gamma_tag_1_ext_cut_fake_vs_gamma_en", "gamma_tag_1_time_bbavg_vertex_gamma_tag_1_ext_cut_fake_vs_gamma_en", 2000, -4e5, 4e5, 1000,0,10);
gamma_tag_1_time_bbavg_vertex_gamma_tag_n_ext_cut_fake_vs_gamma_en = new TH2F("gamma_tag_1_time_bbavg_vertex_gamma_tag_n_ext_cut_fake_vs_gamma_en", "gamma_tag_1_time_bbavg_vertex_gamma_tag_n_ext_cut_fake_vs_gamma_en", 2000, -4e5, 4e5, 1000,0,10);


bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_it_vs_gamma_side = new TH2F("bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_it_vs_gamma_side", "bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_it_vs_gamma_side", 5000, 0, 50,3,0,2);

bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_it = new TH1F("bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_it", "bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_it", 5000, 0, 50);
bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_fr = new TH1F("bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_fr", "bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_fr", 5000, 0, 50);
bb_energy_vertex_gamma_tag_1_int_epair_cut_it_it = new TH1F("bb_energy_vertex_gamma_tag_1_int_epair_cut_it_it", "bb_energy_vertex_gamma_tag_1_int_epair_cut_it_it", 5000, 0, 50);

gamma_tag_vertex_gamma_tag_1_int_cut_energy_vs_time_fr_it= new TH2F("gamma_tag_vertex_gamma_tag_1_int_cut_energy_vs_time_fr_it", "gamma_tag_vertex_gamma_tag_1_int_cut_energy_vs_time_fr_it", 1000, 0, 10, 100, -25, 25);
gamma_tag_vertex_gamma_tag_1_int_cut_energy_vs_time_fr_fr= new TH2F("gamma_tag_vertex_gamma_tag_1_int_cut_energy_vs_time_fr_fr", "gamma_tag_vertex_gamma_tag_1_int_cut_energy_vs_time_fr_fr", 1000, 0, 10, 100, -25, 25);
gamma_tag_vertex_gamma_tag_1_int_cut_energy_vs_time_it_it= new TH2F("gamma_tag_vertex_gamma_tag_1_int_cut_energy_vs_time_it_it", "gamma_tag_vertex_gamma_tag_1_int_cut_energy_vs_time_it_it", 1000, 0, 10, 100, -25, 25);


}


falaise_skeleton_module_ptd::~falaise_skeleton_module_ptd()
{
  std::cout<<"saving histograms"<<std::endl;
  log_file.close();
  save_file->cd();

  // TIMING PLOTS
  time_difference_between_gamma_and_capture->Write();
  time_difference_between_gamma_and_any->Write();
  time_difference_between_gamma_and_capture_lin->Write();
  time_difference_between_gamma_and_any_lin->Write();
  all_calo_hits_energy->Write();
  all_calo_hits_average_energy_per_event->Write();

  all_calo_hits_after_muon->Write();
  bb_ext_after_muon->Write();
  bb_int_after_muon->Write();

  tracks_per_event_hist->Write();
  tracks_per_event_with_partial_assoc_calo_hist->Write();
  tracks_per_event_with_all_assoc_calo_hist->Write();

  average_anode_times->Write();

  energy_four_track_events->Write();
  energy_four_track_gamma_tag1->Write();
  energy_four_track_pp_events->Write();
  energy_four_track_pp_gamma_tag1->Write();


  //3 TRACK EVENTS

  energy_three_track_events->Write();
  combined_gamma_tag_energy_3_track->Write();
  combined_gamma_tag_energy_3_track_and_gamma_tags->Write();
  energy_three_track_events_3_tags->Write();
  energy_three_track_pp_events->Write();
  combined_gamma_tag_energy_3_track_pp->Write();
  combined_gamma_tag_energy_3_track_pp_and_gamma_tags->Write();

  event_rate_hist->Write();

  Pext_hist->Write();
  Pint_hist->Write();
  Pint_Pext_hist->Write();
  Pint_deltat_hist->Write();
  Pext_deltat_hist->Write();
  internal_external_basic_plots->Write();
  track_length_vs_delta_t->Write();
  beta_vs_delta_t->Write();
  tof_vs_delta_t->Write();
  delta_text_hist->Write();
  delta_tint_hist->Write();
  delta_the_exp_int->Write();
  delta_the_exp_ext->Write();
  bb_pext_hist->Write();


  vertex_distance_hist->Write();
  bb_energy->Write();
  bb_energy_vertex_ext_after_gamma_cut->Write();
  bb_energy_vertex_ext_cut->Write();
  bb_energy_vertex_cut->Write();
  bb_energy_time_2D_vertex_cut->Write();
  bb_energy_PEXT_PINT_3D_vertex_cut->Write();
  bb_energy_vertex_gamma_tag_0_int_cut->Write();
  bb_energy_vertex_gamma_tag_0_int_300mincalo_cut->Write();
  bb_energy_vertex_gamma_tag_0_int_300mincalo_noptdcalos_cut->Write();

  bb_time_vertex_gamma_tag_0_cut->Write();
  gamma_tag_vertex_gamma_tag_1_int_cut->Write();
  total_energy_vertex_gamma_tag_0_ext_cut->Write();

  gamma_tag_vertex_gamma_tag_1_int_epair_cut->Write();
  bb_energy_vertex_gamma_tag_1_int_epair_cut->Write();
  bb_energy_vertex_gamma_tag_1_int_cut->Write();

  bb_energy_vertex_gamma_tag_1_int_epair_cut_it_it_truth_pp->Write();
  bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_it_truth_pp->Write();
  bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_fr_truth_pp->Write();
  bb_energy_vertex_gamma_tag_0_int_pptruth_cut->Write();


  bb_energy_vertex_gamma_tag_0_ext_cut->Write();
  bb_energy_vertex_gamma_tag_1_ext_cut->Write();
  bb_energy_vertex_gamma_tag_2_ext_cut->Write();
  bb_energy_vertex_gamma_tag_3_ext_cut->Write();

  gamma_tag_vertex_gamma_tag_1_ext_cut->Write();
  gamma_tag_vertex_gamma_tag_2_ext_cut->Write();
  gamma_tag_vertex_gamma_tag_3_ext_cut->Write();

  gamma_tag_1_time_bbavg_vertex_gamma_tag_1_ext_cut->Write();
  gamma_tag_1_time_bbavg_vertex_gamma_tag_1_ext_cut_fake->Write();
  gamma_tag_1_time_bbavg_vertex_gamma_tag_n_ext_cut_fake->Write();
  gamma_tag_2_time_bbavg_vertex_gamma_tag_2_ext_cut->Write();
  gamma_tag_3_time_bbavg_vertex_gamma_tag_3_ext_cut->Write();

  //////NEW COMPARISON PLOTS
  bb_energy_vertex_gamma_tag_0_extPINT_cut->Write();
  bb_energy_vertex_gamma_tag_0_ext_BADom_cut->Write();
  bb_energy_vertex_gamma_tag_0_ext_BADom_BADg_cut->Write();
  bb_energy_vertex_gamma_tag_0_int_BADom_cut->Write();
  bb_energy_vertex_gamma_tag_0_int_BADom_BADg_cut->Write();
  bb_energy_vertex_gamma_tag_0_intBASIC_cut->Write();
  bb_energy_vertex_int_BADom_BADg_cut->Write();
  gamma_tag_time_no_real_gamma_int->Write();

  all_calo_hits_energy_before_neutron->Write();
  all_calo_hits_average_energy_per_event_before_neutron->Write();
  bb_energy_vertex_cut_before_neutron->Write();
  tracks_per_event_hist_before_neutron->Write();
  bb_energy_before_neutron->Write();
  gamma_tag_neutron_BG->Write();
  gamma_tag_neutron_BG_5_6->Write();
  gamma_tag_1_gamma_neutron_BG_5_6->Write();
  gamma_tag_1_gamma_neutron_BG_5_6_timecut->Write();
  gamma_tag_gamma_BG_35_45->Write();
  gamma_tag_1_gamma_gamma_BG_35_45->Write();


  energy_one_track_events_no_gamma->Write();
  energy_gamma_one_track_events_1_gamma->Write();
  energy_one_track_events->Write();
  energy_gamma_one_track_events_full->Write();
  energy_gamma_one_track_events_split->Write();

  bb_energy_vertex_ext_fr_fr_cut->Write();
  bb_energy_vertex_ext_fr_it_cut->Write();
  bb_energy_vertex_ext_it_fr_cut->Write();
  bb_energy_vertex_ext_it_it_cut->Write();

  bb_energy_vertex_int_it_it_cut->Write();
  bb_energy_vertex_int_fr_fr_cut->Write();
  bb_energy_vertex_int_fr_it_cut->Write();
  
  bb_VERTEX_vertex_ext_cut->Write();
  bb_VERTEX_vertex_int_gamma_tag_0_cut->Write();
  bb_VERTEX_vertex_ext_fr_fr_cut->Write();
  bb_VERTEX_vertex_ext_fr_it_cut->Write();
  bb_VERTEX_vertex_ext_it_fr_cut->Write();
  bb_VERTEX_vertex_ext_it_it_cut->Write();

  bb_calo_vertex_ext_cut->Write();
  bb_calo_vertex_int_gamma_tag_0_cut->Write();
  bb_calo_vertex_ext_fr_fr_cut->Write();
  bb_calo_vertex_ext_fr_it_cut->Write();
  bb_calo_vertex_ext_it_fr_cut->Write();
  bb_calo_vertex_ext_it_it_cut->Write();

  bb_tracker_vertex_ext_cut->Write();
  bb_tracker_vertex_int_gamma_tag_0_cut->Write();
  bb_tracker_vertex_ext_fr_fr_cut->Write();
  bb_tracker_vertex_ext_fr_it_cut->Write();
  bb_tracker_vertex_ext_it_fr_cut->Write();
  bb_tracker_vertex_ext_it_it_cut->Write();

  gamma_tag_1_gamma_neutron_BG_5_6_time_vs_energy->Write();
  gamma_tag_vertex_gamma_tag_1_int_cut_energy_vs_time->Write();
  energy_four_track_pp_events_energy_vs_time->Write();
  energy_three_track_pp_events_energy_vs_time->Write();

  gamma_tag_1_time_bbavg_vertex_gamma_tag_1_ext_cut_fake_vs_bb_en->Write();
  gamma_tag_1_time_bbavg_vertex_gamma_tag_n_ext_cut_fake_vs_bb_en->Write();
  gamma_tag_1_time_bbavg_vertex_gamma_tag_1_ext_cut_fake_vs_gamma_en->Write();
  gamma_tag_1_time_bbavg_vertex_gamma_tag_n_ext_cut_fake_vs_gamma_en->Write();

  bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_it_vs_gamma_side->Write();

  bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_it->Write();
  bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_fr->Write();
  bb_energy_vertex_gamma_tag_1_int_epair_cut_it_it->Write();

  gamma_tag_vertex_gamma_tag_1_int_cut_energy_vs_time_fr_it->Write();
  gamma_tag_vertex_gamma_tag_1_int_cut_energy_vs_time_fr_fr->Write();
  gamma_tag_vertex_gamma_tag_1_int_cut_energy_vs_time_it_it->Write();




// for (auto hist_om : om_bb_spec_hists) {
//     std::cout << "writing om histogram" << std::endl;
//     if (hist_om && !hist_om->IsZombie()) {
//         hist_om->Write();
//     } else if (hist_om && hist_om->IsZombie()) {
//         std::cerr << "Warning: Histogram is a zombie and will not be written." << std::endl;
//     }
// }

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

//std::cout<<"Event number: "<<event_number<<std::endl;

// const snemo::datamodel::unified_digitized_data & UDD = event.get<snemo::datamodel::unified_digitized_data>("UDD");

//   const int32_t & run_id = UDD.get_run_id();
//   const int32_t & event_id = UDD.get_event_id();
//   std::cout << "======== UDD bank of run " << run_id << " event " << event_id << " ========" << std::endl;

//   // Browse UDD calorimeter hits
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



  // if (!event.has("PTD")) {
   
  //   event_number++;
  //   return dpp::base_module::PROCESS_SUCCESS;
  // }
const auto & eh = event.get<snemo::datamodel::event_header>("EH");
const auto & timestamp = eh.get_timestamp();
auto ts_seconds = timestamp.get_seconds();
auto ts_ps = timestamp.get_picoseconds();
const int64_t one_trillion = 1000000000000;
int64_t current_seconds = ts_seconds - start_time_seconds;
int64_t current_ps = ts_ps - start_time_ps;
int64_t current_time = (current_seconds * one_trillion + current_ps);
//std::cout<<"time values: seconds"<<current_seconds<<" ps: "<<current_ps<<std::endl;
double_t current_time_ns = (current_time)*pow(1000,-1);
//std::cout<<"Current time ns: "<<current_time_ns<<std::endl;

if (muon_veto == true){
  if (abs(current_time_ns-muon_veto_time_ns)>2e+6){
    muon_veto=false;
  }
}


event_rate_hist->Fill(current_seconds);

bool this_is_data = true;

if (event_number==0){
const int run_number = eh.get_id().get_run_number();
run_num=run_number;

std::cout << "Timestamp: " << ts_seconds << " seconds and " << ts_ps << " picoseconds." << std::endl;

start_time_seconds = ts_seconds;
start_time_ps = ts_ps;
std::cout<<"Run number: "<<run_number<<std::endl;
std::cout<<"Start time: "<<start_time_seconds<<std::endl;
std::cout<<"Start time ps: "<<ts_ps<<std::endl;

if (run_number==-2){
  this_is_data = false;
  //find_cut_events(cut_events_number);
  std::cout << "cut_events_number: ";
  for (const auto& num : cut_events_number) {
      std::cout << num << " ";
  }
  std::cout << std::endl;
}

stop_time=0;
start_time=0;
//////////LOAD IN LIST OF DEAD OM
std::cout<<"Loading in bad OM"<<std::endl;
find_dead_OMs(bad_OM_numbers);
find_neutron_bg_event_time(neutron_bg_event_time,neutron_bg_event_num,run_number);



if (run_number!=-2){
    std::vector<double> start_stop_vec = find_stop_time(run_number);
    start_time = start_stop_vec.at(0);
    stop_time = start_stop_vec.at(1);
  }
std::cout<<"Run number: "<<run_number<<" Using Stop Time: "<<stop_time<<std::endl;
}
//std::cout<<"Current time ns since run start: "<<current_time_ns<<std::endl;
int current_time_stamp = ts_seconds - start_time;



////////////////////////////SD BANK SEARCH
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////

// Static variable to persist across events (Longterm variable)
  geomtools::vector_3d long_term_vertex_coord;
  bool event_is_pair_production=false;
  bool event_is_pair_production_vertex_check=false;
  // Skip processing if SD bank is not present
  if (run_num==-2){
// std::cout<<"SEARCHING SD BANK"<<std::endl;

  // Retrieve the SD bank  
  const mctools::simulated_data & SD = event.get<mctools::simulated_data>("SD");

  size_t nb_tracker_step_hits = SD.has_step_hits("__visu.tracks") ? SD.get_step_hits("__visu.tracks").size() : 0;

  // -------------------------------------------------------------------
  // SELECTION LOGIC 
  // -------------------------------------------------------------------
  
  struct ParticleCandidate {
      int track_id;
      int parent_id;
      geomtools::vector_3d position;
      bool reached_tracker; // Flag to check if it entered tracking gas
  };

  std::vector<ParticleCandidate> e_plus_candidates;
  std::vector<ParticleCandidate> e_minus_candidates;
  std::vector<int> seen_track_ids;
  std::vector<int> gamma_in_foil_track_ids; // NEW: Store valid gamma IDs

  if (nb_tracker_step_hits > 0)
    {
      // Browse the tracker step hits
      for (const auto & a_step_hit : SD.get_step_hits("__visu.tracks"))
      {
        const std::string name = a_step_hit->get_particle_name();
        const std::string process_name = a_step_hit->get_creator_process_name();
        const std::string material_name = a_step_hit->base_step_hit::get_material_name();
        
        const int track_id = a_step_hit->get_track_id();
        const int parent_track_id = a_step_hit->get_parent_track_id();
        // std::cout << "Track ID: " << track_id << ", Parent ID: " << parent_track_id 
        //           << ", Particle: " << name << ", Process: " << process_name 
        //           << ", Material: " << material_name << std::endl;
        
        // --- 1. Identify Gammas in Source Foil (Restored Logic) ---
        //std::cout<<"SEARCHING SD: "<<material_name<<" "<<name<<std::endl;
        if (material_name.find("se82") != std::string::npos && name == "gamma") { // used to be bb_source_material.basic
             // Only add if not already in list
             if (std::find(gamma_in_foil_track_ids.begin(), gamma_in_foil_track_ids.end(), track_id) == gamma_in_foil_track_ids.end()) {
                 gamma_in_foil_track_ids.push_back(track_id);
               //   std::cout << "****************gamma in foil: " << track_id << std::endl;
             }
        }

        // --- 2. Identify Candidates Born in Foil ---
        // We check 'seen_track_ids' to ensure we only grab creation parameters once per particle
        if (std::find(seen_track_ids.begin(), seen_track_ids.end(), track_id) == seen_track_ids.end()) {
             
             geomtools::vector_3d pos = a_step_hit->get_position_start();

             // Check for e+ from conversion in source foil
             if (process_name == "conv" && name == "e+" && material_name.find("se82") != std::string::npos) {
                 seen_track_ids.push_back(track_id);
                 e_plus_candidates.push_back({track_id, parent_track_id, pos, false});
                // std::cout<<"E-E+ candidaete found in foil: Track ID "<<track_id<<" Parent ID "<<parent_track_id<<" Position ("<<pos.x()<<","<<pos.y()<<","<<pos.z()<<")"<<std::endl;
             }

             // Check for e- from conversion in source foil
             else if (process_name == "conv" && name == "e-" && material_name.find("se82") != std::string::npos) {
                 seen_track_ids.push_back(track_id);
                 e_minus_candidates.push_back({track_id, parent_track_id, pos, false});
                // std::cout<<"E-E+ candidaete found in foil: Track ID "<<track_id<<" Parent ID "<<parent_track_id<<" Position ("<<pos.x()<<","<<pos.y()<<","<<pos.z()<<")"<<std::endl;
             }
        }

        // --- 3. Tracker Gas Check (Restored Logic) ---
        if (material_name == "tracking_gas") {
            for (auto & cand : e_plus_candidates) {
                if (cand.track_id == track_id) cand.reached_tracker = true;
            }
            for (auto & cand : e_minus_candidates) {
                if (cand.track_id == track_id) cand.reached_tracker = true;
            }
        }

      } // End loop over hits

      // -------------------------------------------------------------------
      // CHECK PAIR PRODUCTION CRITERIA
      // -------------------------------------------------------------------

      for (const auto& e_plus : e_plus_candidates) {
        for (const auto& e_minus : e_minus_candidates) {
            
            // Criteria A: Must share same Parent ID
            if (e_plus.parent_id != e_minus.parent_id) continue;

            // Criteria B: That Parent ID must be a known Gamma from Source Foil (Restored Logic)
            if (std::find(gamma_in_foil_track_ids.begin(), gamma_in_foil_track_ids.end(), e_plus.parent_id) == gamma_in_foil_track_ids.end()) {
                continue; // Parent is not a valid source foil gamma
            }

            // Criteria C: BOTH must have reached the tracker
            if (!e_plus.reached_tracker || !e_minus.reached_tracker) continue;

            // Criteria D: Distance < 500mm
            double dist_x = e_plus.position.x() - e_minus.position.x();
            double dist_y = e_plus.position.y() - e_minus.position.y();
            double dist_z = e_plus.position.z() - e_minus.position.z();
            double distance = std::sqrt(dist_x*dist_x + dist_y*dist_y + dist_z*dist_z);
            //std::cout<<"PAIR PRODUCTION DISTANCE CHECK: "<<distance<<" mm"<<std::endl;
            if (distance < 500.0) {
                
                event_is_pair_production = true;
                long_term_vertex_coord = e_plus.position; 

                // std::cout << "Event " << event_number << ": Pair Production Match Found!" << std::endl;
                // std::cout << "  Parent Gamma ID: " << e_plus.parent_id << std::endl;
                // std::cout<<"  e+ Track ID: " << e_plus.track_id << ", Position: (" 
                //           << e_plus.position.x() << ", " << e_plus.position.y() << ", " << e_plus.position.z() << ")" << std::endl;
                // std::cout<<"  e- Track ID: " << e_minus.track_id << ", Position: ("
                //           << e_minus.position.x() << ", " << e_minus.position.y() << ", " << e_minus.position.z() << ")" << std::endl;
                //std::cout<<"PAIR PRODUCTION EVENT FOUND  Distance between e+ and e-: " << distance << " mm" << std::endl;
                goto end_pair_search; 
            }
        }
      }
      end_pair_search:;
    }}

//////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////






//std::cout<<"Current time: "<<current_time_stamp<<std::endl;
//std::cout<<"Event number: "<<event_number<<" Timestamp: "<<timestamp<<std::endl;
if (stop_time!=-10){
 if (current_time_stamp>stop_time && stop_time!=0) {
  event_number++;
  std::cout<<"Event after stop time, skipping rest of file"<<std::endl;
  return dpp::base_module::PROCESS_SUCCESS;
 }}

  //std::cout<<"Processing event number: "<<event_number<<" run number: "<<run_number<<std::endl;
double_t neutron_event_time=-1;
bool possible_neutron_event_tag=false;

for (size_t i = 0; i < neutron_bg_event_time.size(); ++i) {
    double_t event_time = neutron_bg_event_time[i];
    int event_num_ = neutron_bg_event_num[i];
    if (std::abs(event_time - current_time_ns) < 2000000  && event_num_ != event_number) {
        possible_neutron_event_tag = true;
        neutron_event_time = event_time;
        std::cout << "Found possible neutron bg event at time ns: " << current_time_ns << std::endl;
    }
}


  const snemo::datamodel::particle_track_data & PTD = event.get<snemo::datamodel::particle_track_data>("PTD");
  const snemo::datamodel::precalibrated_data & pCD = event.get<snemo::datamodel::precalibrated_data>("pCD");
  std::vector<bool> energy_unusable_vec;
  std::vector<double> energy_vec;
  std::vector<int> om_num_vec;
  std::vector<double> energy_error_vec;
  std::vector<double> time_vec;
  std::vector<double> time_error_vec;
  vector<int>  particle_type;
  vector<double> track_length_vec;
  vector<double> vertex_posx_vec;
  vector<double> vertex_posy_vec;
  vector<double> vertex_posz_vec;
  vector<geomtools::vector_3d> first_direction_vec;
  vector<bool> selection_unqiue_vec;
  std::vector<std::vector<int>> tracker_cell_nums;

  //vector<geomtools::vector_3d> vertex_vec;
  vector<int> geom_id_sum_vec;

  std::vector<std::vector<std::vector<double>>> particle_verticies_vec;
  vector<double> track_anode_time_vec;
  bool tracker_hits_unique_event_value=true;

  bool track_has_2_calos = false;

//std::cout<<"-----------------------------------------------Processing event:  "<<event_number<<std::endl;
/////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////LOOP OVER TRACKS IN PTD BANK///////////////////////////////
/////////////////////////////////////////////////////////////////////////////////////////
int track_counter=0;

int pcd_calo_counter = 0;
 int cd_calo_counter=0;
 bool supressed_calo_hits=false;
  for (const auto & calo_hit : pCD.calorimeter_hits()) {
    pcd_calo_counter+=1;
  }


  for (const datatools::handle<snemo::datamodel::particle_track> & particle : PTD.particles()) {
    std::vector<int> tracker_cell_nums_single_track;
    ////GET CALO HITS LINKED TO TRACK
    const auto& calorimeter_hits = particle->get_associated_calorimeter_hits();
    ///GET DIRECTION OF TRACK
    const snemo::datamodel::tracker_trajectory &trajectory = particle->get_trajectory();
    ///GET LENGTH OF TRACK
    const auto& track_length = trajectory.get_pattern().get_shape().get_length();
    ///GET FIRST DIRECTION OF TRACK
    geomtools::vector_3d first_direction = trajectory.get_pattern().get_first_direction();

    track_counter+=1;

    //geomtools::vector_3d vertex= vtx.get_spot().get_position();
    ///GET VERTEX POINT OF TRACK
    const auto &particle_vertices = particle->get_vertices();
    double source_x=-1;
    double source_y=-1;
    double source_z=-1;

    std::vector<std::vector<double>> vertex_pos_single_track_vec= {};
    double energy=-1;
    int om_num=-1;
    double energy_error=-1;
    double time=-1;
    double time_error=-1;
    std::array<int, 5> SWCR_type = {-1, -1, -1, -1, -1};
    double average_anode_time=0;
    int cell_counter=0;
    
    bool tracker_hits_unique=true;

    ///GET TRACKER HITS LINKED TO TRACK
    const auto& tracker_hits_ptd = trajectory.get_cluster().hits();
     int geom_id_sum = 0;
     for (const auto & tracker_hit_ptd : tracker_hits_ptd) {
    ///LOOP OVER TRACKER HITS LINKED TO TRACK TO IDENTIFY UNIQUE TRACKS - needed because when a track isn't associated to a calo hit its hard to tell if the tracks been double fitted
if ( tracker_hit_ptd->get_auxiliaries().has_key("pCD.parent") ) {
   const int pCD_index = tracker_hit_ptd->get_auxiliaries().fetch_integer("pCD.parent");
   const auto & pcd_tracker_hit = pCD.tracker_hits().at(pCD_index);
   const auto tracker_geom_id_1 = pcd_tracker_hit->get_geom_id().get(1);
   const auto tracker_geom_id_2 = pcd_tracker_hit->get_geom_id().get(2);
   const auto tracker_geom_id_3 = pcd_tracker_hit->get_geom_id().get(3);
   const auto anode_time_for_track_hit =  pcd_tracker_hit->get_anodic_time();
   if (event_number==34244){
    std::cout<<"Anode time   "<<anode_time_for_track_hit<<std::endl;
    std::cout<<"Tracker anode time counter: "<<cell_counter<<std::endl;
    std::cout<<"current tracker time sum: "<<average_anode_time<<std::endl;
   }
   average_anode_time+=anode_time_for_track_hit;
   cell_counter+=1;


   int tracker_geom_id = tracker_geom_id_1*9*113 + tracker_geom_id_2*9 + tracker_geom_id_3;
   geom_id_sum+=tracker_geom_id;
   tracker_cell_nums_single_track.push_back(tracker_geom_id);
}}
if (average_anode_time>0){
average_anode_time = average_anode_time/cell_counter;}



//std::cout<<"Average anode time for track: "<<track_counter<<" is: "<<average_anode_time<<std::endl;


//OLD ROUGH DOUBLE TRACK FIT SELECTION
// if (std::find(geom_id_sum_vec.begin(), geom_id_sum_vec.end(), geom_id_sum) != geom_id_sum_vec.end()){
//   tracker_hits_unique = false;
//   tracker_hits_unique_event_value = false;
// }

//NEW SPECIFIC CELL TRACK FIT SELECTION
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
    tracker_hits_unique_event_value = false;
}

geom_id_sum_vec.push_back(geom_id_sum);
tracker_cell_nums.push_back(tracker_cell_nums_single_track);

///Should only have 1 particle vertex I think?
int counter=0;
 
    for (datatools::handle<snemo::datamodel::vertex> iVertex : particle_vertices) {
      snemo::datamodel::vertex vtx = iVertex.get();
      if (vtx.is_on_source_foil()) {
        source_x =  vtx.get_spot().get_position().x();
        source_y =  vtx.get_spot().get_position().y();
        source_z =  vtx.get_spot().get_position().z();
        std::vector<double> pos_to_add = {source_x, source_y, source_z};
        vertex_pos_single_track_vec.push_back(pos_to_add);
        counter+=1;
                      }
}

    if (vertex_pos_single_track_vec.size()==0){
      for (datatools::handle<snemo::datamodel::vertex> iVertex : particle_vertices) {
        snemo::datamodel::vertex vtx = iVertex.get();
      if (vtx.is_on_reference_source_plane()) {
            source_x =  vtx.get_spot().get_position().x();
            source_y =  vtx.get_spot().get_position().y();
            source_z =  vtx.get_spot().get_position().z();
            std::vector<double> pos_to_add = {source_x, source_y, source_z};
            vertex_pos_single_track_vec.push_back(pos_to_add);
            counter+=1;
            //std::cout<<"Vertex not on source foil"<<std::endl;
          }}}


    ///////////////////////////////////////////////////// CODE TO CHECK THE CALO HITS ARE UNIQUE AND NOT REPEATED
    bool unique = true;
    int counter_calo_hits_assoc=0;
    bool om_dead;
    if (!calorimeter_hits.empty()) {
      energy = calorimeter_hits[0]->get_energy() / CLHEP::MeV; 
 
      //energy = calorimeter_hits[0].get().get_auxiliaries().fetch_real("evis_bcu");//  DO WE NEED TO USE BCU STILL????? UNSURE
      energy_error = calorimeter_hits[0]->get_sigma_energy() / CLHEP::MeV;

      for (datatools::handle<snemo::datamodel::calibrated_calorimeter_hit> iCaloHit :calorimeter_hits)
      {counter_calo_hits_assoc+=1;}

      //std::cout<<"counter_calo_hits_assoc: "<<counter_calo_hits_assoc<<std::endl;

      if (counter_calo_hits_assoc>1){
      track_has_2_calos=true;
      }

      time = calorimeter_hits[0]->get_time() / CLHEP::ns;
      time_error = calorimeter_hits[0]->get_sigma_time() / CLHEP::ns;
      const geomtools::geom_id & calo_geom_id_tracks = calorimeter_hits[0]->get_geom_id();
      

      for (size_t i = 0; i < energy_vec.size(); ++i) {
        if (energy_vec.at(i) == energy) {
          unique = false;
        
        }
      }
      
      /////////////////////////ADDING ALL VARIABLES TO A VECTOR FOR EACH TRACK IF THEY PASS THE UNIQUENESS TEST

      
        int OM_num = snemo::datamodel::om_num(calo_geom_id_tracks);
        om_num=OM_num;
        om_dead = is_OM_dead(bad_OM_numbers,OM_num);
       // std::cout<<"OM num: "<<OM_num<<" is dead: "<<om_dead<<std::endl;
      }

                if (energy<0.35){
                  energy=-1; //apply threshold cut by making calo hits below thresold as if they had no energy
                }

                if (tracker_hits_unique && track_has_2_calos==false) {
                //  std::cout << "track and calos are unique: " << std::endl;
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
                    if (unique){
                    selection_unqiue_vec.push_back(true);}
                    else{
                    selection_unqiue_vec.push_back(false);
                    }}
         
              else {
              //  std::cout << "track or calos are NOT unique: " << std::endl;
              }

  }
// bool has_578 = false;
// bool has_525 = false;
// for (const auto& e : energy_vec) {
//     if (std::abs(e - 0.578) < 0.01) has_578 = true;
//     if (std::abs(e - 0.525) < 0.01) has_525 = true;
// }
// if (has_578 && has_525) {
//     std::cout << event_number << "************************************************************"<<std::endl;
// }
// if (event_number == 34244) {
//     auto print_vec = [](const auto& vec, const std::string& name) {
//         std::cout << name << ": ";
//         for (const auto& v : vec) std::cout << v << " ";
//         std::cout << std::endl;
//     };
//     std::cout << "SPECIAL EVENT - DEBUG ************************************" << std::endl;
//     print_vec(energy_unusable_vec, "energy_unusable_vec");
//     print_vec(energy_vec, "energy_vec");
//     print_vec(om_num_vec, "om_num_vec");
//     print_vec(energy_error_vec, "energy_error_vec");
//     print_vec(time_vec, "time_vec");
//     print_vec(time_error_vec, "time_error_vec");
//     print_vec(track_length_vec, "track_length_vec");
//     print_vec(vertex_posx_vec, "vertex_posx_vec");
//     print_vec(vertex_posy_vec, "vertex_posy_vec");
//     print_vec(vertex_posz_vec, "vertex_posz_vec");
//     print_vec(first_direction_vec, "first_direction_vec");
//     // Custom print for particle_verticies_vec (vector<vector<vector<double>>>)
//     std::cout << "particle_verticies_vec:" << std::endl;
//     for (size_t i = 0; i < particle_verticies_vec.size(); ++i) {
//         std::cout << "  Particle " << i << ":" << std::endl;
//         for (size_t j = 0; j < particle_verticies_vec[i].size(); ++j) {
//             std::cout << "    Position " << j << ": ";
//             for (const auto& val : particle_verticies_vec[i][j]) {
//                 std::cout << val << " ";
//             }
//             std::cout << std::endl;
//         }
//     }
//     print_vec(track_anode_time_vec, "track_anode_time_vec");
//     print_vec(selection_unqiue_vec, "selection_unqiue_vec");
// }


  std::vector<double> energy_vec_full;
  std::vector<double> time_vec_full;
  std::vector<std::array<int, 4>> SWCR_vector;
  std::vector<int> omnum_vec_full;

  if (!event.has("CD")) {
  
    return dpp::base_module::PROCESS_SUCCESS;
  }


  const snemo::datamodel::calibrated_data & CD = event.get<snemo::datamodel::calibrated_data>("CD");
  cd_calo_counter = 0;
  double energy_sum_event_calo=0;
  for (const auto & calo_hit : CD.calorimeter_hits()) {
    cd_calo_counter+=1;
    const geomtools::geom_id & calo_geom_id = calo_hit->get_geom_id();
    int OM_num_check = snemo::datamodel::om_num(calo_geom_id);
    std::array<int, 4> SWCR = {-1, -1, -1, -1};

  if (is_OM_dead(bad_OM_numbers,OM_num_check)==false && calo_hit->get_energy()>0.35){
        all_calo_hits_energy->Fill(calo_hit->get_energy());
        if (possible_neutron_event_tag==true){
        all_calo_hits_energy_before_neutron->Fill(calo_hit->get_energy());
        }
        if (muon_veto==true){
          all_calo_hits_after_muon->Fill(calo_hit->get_energy());
        }
        energy_sum_event_calo+=calo_hit->get_energy();
  }


    const double calo_time_ns = calo_hit->get_time() / CLHEP::ns;
    const double calo_energy_mev = calo_hit->get_energy() / CLHEP::MeV;

    //const double calo_energy_mev = calo_hit->get_auxiliaries().fetch_real("evis_bcu");

    bool unique = true;
    for (size_t i = 0; i < energy_vec_full.size(); ++i) {
      if (energy_vec_full.at(i) == calo_energy_mev) {
        unique = false;
      }
    }

    if (unique && calo_energy_mev>0.35) {
      energy_vec_full.push_back(calo_energy_mev);
      time_vec_full.push_back(calo_time_ns);
      SWCR_vector.push_back(SWCR);
      omnum_vec_full.push_back(OM_num_check);
    }


  }

  all_calo_hits_average_energy_per_event->Fill(energy_sum_event_calo);
  if (possible_neutron_event_tag==true){
    all_calo_hits_average_energy_per_event_before_neutron->Fill(energy_sum_event_calo);
  }

   if (cd_calo_counter<pcd_calo_counter){

   supressed_calo_hits = true;

   }

  std::vector<double> gamma_tag_energy;
  std::vector<double> gamma_tag_time;
  std::vector<int> gamma_tag_omnum_vec;
/////CHECKING OM NUMBER DOESNT MATCH VALUE IN ASSOCOCIATED HITS
  //if (check_omnums(SWCR_vector)) {
    for (size_t i = 0; i < energy_vec_full.size(); i++) {
      bool no_match = true;
      for (size_t j = 0; j < energy_vec.size(); j++) {
        if (energy_vec_full.at(i) == energy_vec.at(j)) {
          no_match = false;
          break;
        }
      }
      
      if (no_match) {
        gamma_tag_energy.push_back(energy_vec_full.at(i));
        gamma_tag_time.push_back(time_vec_full.at(i));
        gamma_tag_omnum_vec.push_back(omnum_vec_full.at(i));
      }
   // }
    }


for (size_t i = 0; i < track_anode_time_vec.size(); ++i) {
    average_anode_times->Fill(track_anode_time_vec.at(i) - track_anode_time_vec.at(0));
}

/////////SPLIT EVENTS BASED ON TRACK

std::vector<TimeIndex> sorted_indices;
    sorted_indices.reserve(track_anode_time_vec.size());

    for (size_t i = 0; i < track_anode_time_vec.size(); ++i) {
        sorted_indices.push_back({ track_anode_time_vec[i], i });
    }

    // Sort based on time (Low -> High)

  std::sort(sorted_indices.begin(), sorted_indices.end(), 
      [](const TimeIndex& a, const TimeIndex& b) {
          return a.time < b.time;
      }
  );
    // --- STEP 2: CLUSTER INTO GROUPS ---
    // We create a vector of vectors. Each inner vector represents one "Group" (or Event).
    // It holds the ORIGINAL indices of the hits in that group.
    
    std::vector<std::vector<size_t>> grouped_events;
    
    if (!sorted_indices.empty()) {
        // Start the first group with the first sorted item
        std::vector<size_t> current_group;
        current_group.push_back(sorted_indices[0].original_index);

        // Loop through the rest
        for (size_t i = 1; i < sorted_indices.size(); ++i) {
            
            double current_time = sorted_indices[i].time;
            double prev_time    = sorted_indices[i-1].time;

            // if (event_number == 34244) {
            //     std::cout << "Comparing times: Current: " << current_time 
            //               << " | Previous: " << prev_time 
            //               << " | Difference: " << (current_time - prev_time) 
            //               << std::endl;
            // }
            // NEED TO ADD IN DIFFERENT SEQUENQIAL CHECK CHANGE???
            // CHECK THE CONDITION: Is the gap less than 5?
            if ((current_time - prev_time) < 10000) {
                // Yes: Add to current group
                current_group.push_back(sorted_indices[i].original_index);
            } else {
                // No: The gap is too big. 
                // 1. Push the finished group to the main list
                //std::cout<<"NEW GROUP  "<<current_time<<std::endl;
                grouped_events.push_back(current_group);
                
                // 2. Clear and start a new group
                current_group.clear();
                current_group.push_back(sorted_indices[i].original_index);
            }
        }
        // Don't forget to save the very last group!
        grouped_events.push_back(current_group);
    }

    // --- STEP 3: LOOP OVER NEW GROUPS ---
    // This is how you access the data now.
    
    //std::cout << "Found " << grouped_events.size() << " independent events.\n" << std::endl;


    for (size_t grouped_event_number = 0; grouped_event_number < grouped_events.size(); ++grouped_event_number) {
        //std::cout << "=== EVENT GROUP " << grouped_event_number + 1 << " ===" << std::endl;
        const auto& group = grouped_events[grouped_event_number];
        // --- GET NUMBER OF ENTRIES HERE ---
        size_t numberOfEntries = group.size();
        // Loop over the components (hits) inside this specific group
        
        // for (size_t idx : group) {
        //     // "idx" is the ORIGINAL index. We use it to grab data from ANY vector.
        //     std::cout << "  Original Index: " << idx 
        //               << " | Time: "   << anode_time_average[idx] 
                    

    //////COUNTING TRACKS PER EVENT FOR PLOTTING
    bool assoc_calo=true;
    tracks_per_event_hist->Fill(group.size(), 1);
    for (int b=0;b<group.size();b++){
    if (energy_vec.at(group.at(b))==-1){
    assoc_calo=false;}}
    if (assoc_calo==true){
    tracks_per_event_with_all_assoc_calo_hist->Fill(group.size(), 1);
    }
    else{
    tracks_per_event_with_partial_assoc_calo_hist->Fill(group.size(), 1);
    }


//////////////1 TRACK 1 Unique ASSOC CALO ANALYSIS 

if (group.size() == 1 && energy_vec[group.at(0)] != -1) {
  //std::cout<<"----1 track event-----------------event_number: "<<event_number<<"-----------------------"<<std::endl;

if (energy_unusable_vec[group.at(0)]==false){

double energy_hit_1_1_track = energy_vec.at(group.at(0));
double time_hit_1_1_track = time_vec.at(group.at(0));

/////////CALCULATE NUMBER OF RELATED GAMMA TAGS
      int counter_number_dependant_gamma_tags_track_1=0;
      std::vector<int> vector_indices_of_gamma_tag_track_1;
      int gamma_tags_track_1 = gamma_tag_energy.size();
      for (int c=0;c<gamma_tag_energy.size();c++){
        if (check_gamma_tag(gamma_tag_time.at(c),time_hit_1_1_track)==false){
            counter_number_dependant_gamma_tags_track_1+=1;
            vector_indices_of_gamma_tag_track_1.push_back(c);
    }}
    int real_gamma_tags_track_1 = counter_number_dependant_gamma_tags_track_1;

double sum_1_track_gamma_energy=0;
energy_one_track_events->Fill(energy_hit_1_1_track);
for (int i=0;i<real_gamma_tags_track_1;i++){
  energy_gamma_one_track_events_split->Fill(energy_hit_1_1_track);
  sum_1_track_gamma_energy+=gamma_tag_energy.at(vector_indices_of_gamma_tag_track_1.at(i));
}
sum_1_track_gamma_energy+=energy_hit_1_1_track;
energy_gamma_one_track_events_full->Fill(sum_1_track_gamma_energy);

if (real_gamma_tags_track_1==0){

energy_one_track_events_no_gamma->Fill(energy_hit_1_1_track);

}

if (real_gamma_tags_track_1==1){

energy_gamma_one_track_events_1_gamma->Fill(gamma_tag_energy.at(vector_indices_of_gamma_tag_track_1.at(0)));

}

// // if (real_gamma_tags_track_1==3){


// // }

// //ADD IN THIS MORE COMPLICATED STEP THAT INVOLVES USING GAMMA INDEX!
// // if (gamma_tag_energy.size()==3){
// // if (gamma_tag_time.at(0)>time_vec.at(repeat_calo_hit) && gamma_tag_time.at(1)>time_vec.at(repeat_calo_hit)){//need to add in check that non-uniique calo hit is also before unique calo hit
// // double total_energy_1_track=0;
// // //energy_four_track_gamma_tag1->Fill(gamma_tag_energy.at(0), 1);
// // //if (gamma_tag_energy.at(0)<0.6 && gamma_tag_energy.at(1)<0.6){
// // std::cout<<"----Ideal Event-----------------1track-------------------------event_number: "<<event_number<<"-----------------------"<<std::endl;
// //   for (int c=0;c<3;c++){
// //     if (c!=repeat_calo_hit){
// //     total_energy_1_track+=energy_vec.at(c);
// //     }}
// // energy_one_track_events->Fill(total_energy_1_track);
// // combined_gamma_tag_energy_1_track->Fill(gamma_tag_energy.at(0)+gamma_tag_energy.at(1), 1);
// // combined_gamma_tag_energy_1_track_and_gamma_tags->Fill(gamma_tag_energy.at(0)+gamma_tag_energy.at(1)+total_energy_3_track, 1);
// // //}

// // }}


 }}



//////////////3 TRACK 2 Unique ASSOC CALO ANALYSIS 

    ////////////VERTEX DISTANCE CALC
   
///CHECK FOR 3 TRACK EVENTS, CHECK ALL TRACKS HAVE SOURCE PLANE INTERSECTION - and that 2 have shared vertex intersection
if (group.size() == 3
    && std::all_of(group.begin(), group.end(),
                   [&](auto idx) { return energy_vec.at(idx) != -1; })
    && std::all_of(group.begin(), group.end(),
                   [&](auto idx) { return !energy_unusable_vec.at(idx); })
    && [&]{

        // ------------------------------------------------------------
        // 1) Validate vertices ONLY for tracks in this group
        //    (don’t veto based on other tracks in the event)
        // ------------------------------------------------------------
        for (size_t a = 0; a < group.size(); ++a) {
            const size_t idx = group[a];

            if (idx >= particle_verticies_vec.size()) return false;
            if (particle_verticies_vec[idx].empty()) return false;
            if (particle_verticies_vec[idx][0].size() < 3) return false;

            // Optional: if you still want to reject sentinel values
            // (but size checks are the critical part to avoid segfaults)
            for (const auto &val : particle_verticies_vec[idx][0]) {
                if (val == -1.0) return false;
            }
        }

        // ------------------------------------------------------------
        // 2) Check y,z plane distance for pairs with different energy
        //    IMPORTANT: index with idx1/idx2 (group indices), not a/b
        // ------------------------------------------------------------
        for (size_t a = 0; a < group.size(); ++a) {
            for (size_t b = a + 1; b < group.size(); ++b) {

                const size_t idx1 = group[a];
                const size_t idx2 = group[b];

                if (energy_vec.at(idx1) == energy_vec.at(idx2)) continue;

                // These are now guaranteed by the validation loop above,
                // but keeping them is fine if you prefer belt-and-braces:
                if (idx1 >= particle_verticies_vec.size() || idx2 >= particle_verticies_vec.size()) continue;
                if (particle_verticies_vec[idx1].empty() || particle_verticies_vec[idx2].empty()) continue;
                if (particle_verticies_vec[idx1][0].size() < 3 || particle_verticies_vec[idx2][0].size() < 3) continue;

                const double y1 = particle_verticies_vec[idx1][0][1];
                const double z1 = particle_verticies_vec[idx1][0][2];
                const double y2 = particle_verticies_vec[idx2][0][1];
                const double z2 = particle_verticies_vec[idx2][0][2];

                const double yz_dist = std::hypot(y1 - y2, z1 - z2);
                if (yz_dist <= 100.0) return true;
            }
        }

        return false;
    }())
{
  int unique_counter=0;
  int repeat_calo_hit=-10;
  //this is selecting two tracks coming from same calo hit!
for (int v=0;v<group.size();v++){
  if (selection_unqiue_vec.at(group.at(v))==false){
  unique_counter+=1;
  repeat_calo_hit=v;
  }
}

if (unique_counter==1){
    double avg_time_3_track;
    for (int c=0;c<3;c++){
    if (c!=repeat_calo_hit){
    avg_time_3_track+=time_vec.at(group.at(c));
    }}
    avg_time_3_track=avg_time_3_track/2;

/////////CALCULATE NUMBER OF RELATED GAMMA TAGS
      int counter_number_dependant_gamma_tags_3_track=0;
      std::vector<int> vector_indices_of_gamma_tag_3_track;
      int gamma_tags = gamma_tag_energy.size();
      for (int c=0;c<gamma_tag_energy.size();c++){
        if (check_gamma_tag(gamma_tag_time.at(c),avg_time_3_track)==false){
            counter_number_dependant_gamma_tags_3_track+=1;
            vector_indices_of_gamma_tag_3_track.push_back(c);
    }}
    int real_gamma_tags_3_track = counter_number_dependant_gamma_tags_3_track;


if (real_gamma_tags_3_track==2){
if (gamma_tag_time.at(vector_indices_of_gamma_tag_3_track.at(0))>time_vec.at(group.at(repeat_calo_hit)) && gamma_tag_time.at(vector_indices_of_gamma_tag_3_track.at(1))>time_vec.at(group.at(repeat_calo_hit)) && time_vec.at(group.at(repeat_calo_hit))<=time_vec.at(group.at(0)) && time_vec.at(group.at(repeat_calo_hit))<=time_vec.at(group.at(1)) && time_vec.at(group.at(repeat_calo_hit))<=time_vec.at(group.at(2))){//need to add in check that non-uniique calo hit is also before unique calo hit
double total_energy_3_track=0;
//energy_four_track_gamma_tag1->Fill(gamma_tag_energy.at(0), 1);
//if (gamma_tag_energy.at(0)<0.6 && gamma_tag_energy.at(1)<0.6){
std::cout<<"----Ideal Event-----------------3track-------------------------event_number: "<<event_number<<"-----------------------"<<std::endl;
  for (int c=0;c<3;c++){
    if (c!=repeat_calo_hit){
    total_energy_3_track+=energy_vec.at(group.at(c));
    }}

double gamma_tag_energy_sum = gamma_tag_energy.at(vector_indices_of_gamma_tag_3_track.at(0))+gamma_tag_energy.at(vector_indices_of_gamma_tag_3_track.at(1));
double gamma_tag_time_difference = avg_time_3_track - 0.5*(gamma_tag_time.at(vector_indices_of_gamma_tag_3_track.at(0))+gamma_tag_time.at(vector_indices_of_gamma_tag_3_track.at(1)));

energy_three_track_pp_events->Fill(total_energy_3_track);
energy_three_track_pp_events_energy_vs_time->Fill(gamma_tag_energy_sum,gamma_tag_time_difference);
combined_gamma_tag_energy_3_track_pp->Fill(gamma_tag_energy_sum, 1);
combined_gamma_tag_energy_3_track_pp_and_gamma_tags->Fill(gamma_tag_energy_sum+total_energy_3_track, 1);
//}

}


}


if (time_vec.at(group.at(repeat_calo_hit))<=time_vec.at(group.at(0)) && time_vec.at(group.at(repeat_calo_hit))<=time_vec.at(group.at(1)) && time_vec.at(group.at(repeat_calo_hit))<=time_vec.at(group.at(2))){//need to add in check that non-uniique calo hit is also before unique calo hit
double total_energy_3_track=0;
//energy_four_track_gamma_tag1->Fill(gamma_tag_energy.at(0), 1);
//if (gamma_tag_energy.at(0)<0.6 && gamma_tag_energy.at(1)<0.6){
std::cout<<"----Ideal Event-----------------3track-------------------------event_number: "<<event_number<<"-----------------------"<<std::endl;
  for (int c=0;c<3;c++){
    if (c!=repeat_calo_hit){
    total_energy_3_track+=energy_vec.at(group.at(c));
    }}
energy_three_track_events->Fill(total_energy_3_track);
double sum_gamma_tag_energy = 0.0;
for (size_t i = 0; i < vector_indices_of_gamma_tag_3_track.size(); ++i) {
    sum_gamma_tag_energy += gamma_tag_energy.at(vector_indices_of_gamma_tag_3_track.at(i));
}
combined_gamma_tag_energy_3_track->Fill(sum_gamma_tag_energy, 1);
combined_gamma_tag_energy_3_track_and_gamma_tags->Fill(sum_gamma_tag_energy + total_energy_3_track, 1);
//}
if (real_gamma_tags_3_track==3){
energy_three_track_events_3_tags->Fill(sum_gamma_tag_energy,1);
}

}






}}







//////////////4 TRACK 3 Unique ASSOC CALO ANALYSIS   - pair production from calo where e+ passes through foil

if (group.size() == 4
    && std::all_of(group.begin(), group.end(),
                   [&](auto idx) { return energy_vec.at(idx) != -1; })
    && std::all_of(group.begin(), group.end(),
                   [&](auto idx) { return !energy_unusable_vec.at(idx); }))
{
    
  int unique_counter=0;
  int repeat_calo_hit=-10;
  //this is selecting two tracks coming from same calo hit!
for (int v=0;v<group.size();v++){
  if (selection_unqiue_vec.at(group.at(v))==false){
  unique_counter+=1;
  repeat_calo_hit=v;
  }
}
if (unique_counter==1){

    double avg_time_4_track;
    for (int c=0;c<4;c++){
    if (c!=repeat_calo_hit){
    avg_time_4_track+=time_vec.at(group.at(c));
    }}
    avg_time_4_track=avg_time_4_track/3;

/////////CALCULATE NUMBER OF RELATED GAMMA TAGS
      int counter_number_dependant_gamma_tags_4_track=0;
      std::vector<int> vector_indices_of_gamma_tag_4_track;
      int gamma_tags = gamma_tag_energy.size();
      for (int c=0;c<gamma_tag_energy.size();c++){
        if (check_gamma_tag(gamma_tag_time.at(c),avg_time_4_track)==false){
            counter_number_dependant_gamma_tags_4_track+=1;
            vector_indices_of_gamma_tag_4_track.push_back(c);
    }}
    int real_gamma_tags_4_track = counter_number_dependant_gamma_tags_4_track;


if (real_gamma_tags_4_track==1){

if (
    std::all_of(group.begin(), group.begin() + 4, [&](auto idx) {
        return gamma_tag_time.at(vector_indices_of_gamma_tag_4_track.at(0)) > time_vec.at(idx);
    }) &&
    std::all_of(group.begin(), group.begin() + 4, [&](auto idx) {
        return time_vec.at(group.at(repeat_calo_hit)) <= time_vec.at(idx);
    })
) {


double avg_two_largest=0;
std::vector<double> selected_energies;
for (int c = 0; c < 4; c++) {
    if (c != repeat_calo_hit) {
        selected_energies.push_back(time_vec.at(group.at(c)));
    }
}
if (selected_energies.size() < 2) {
    std::cerr << "Not enough elements to compute average of two largest." << std::endl;
} else {
    std::sort(selected_energies.begin(), selected_energies.end(), std::greater<double>());
    avg_two_largest = (selected_energies[0] + selected_energies[1]) / 2.0;
    std::cout << "Average of two largest energies: " << avg_two_largest << std::endl;
}
std::cout<<"AVG 2 LARGEST **********************"<<avg_two_largest-gamma_tag_time.at(vector_indices_of_gamma_tag_4_track.at(0))<<std::endl;
energy_four_track_pp_events_energy_vs_time->Fill(gamma_tag_energy.at(vector_indices_of_gamma_tag_4_track.at(0)),avg_two_largest-gamma_tag_time.at(vector_indices_of_gamma_tag_4_track.at(0)));

double total_energy_4_track=0;
if (gamma_tag_energy.at(vector_indices_of_gamma_tag_4_track.at(0))<0.6){
  energy_four_track_pp_gamma_tag1->Fill(gamma_tag_energy.at(vector_indices_of_gamma_tag_4_track.at(0)), 1);
  for (int c=0;c<4;c++){
    if (c!=repeat_calo_hit){
    total_energy_4_track+=energy_vec.at(group.at(c));}}
energy_four_track_pp_events->Fill(total_energy_4_track);

 
}}}

double total_energy_4_track_2=0;
std::cout<<"----Ideal Event---4TRACK---------------------------------------event_number: "<<event_number<<"-----------------------"<<std::endl;
  for (int c=0;c<4;c++){
    if (c!=repeat_calo_hit){
    total_energy_4_track_2+=energy_vec.at(group.at(c));}}
energy_four_track_events->Fill(total_energy_4_track_2);

double gamma_energy_4_track = 0.0;
for (size_t n = 0; n < real_gamma_tags_4_track; ++n) {
    gamma_energy_4_track += gamma_tag_energy.at(vector_indices_of_gamma_tag_4_track.at(n));
}
energy_four_track_gamma_tag1->Fill(gamma_energy_4_track+total_energy_4_track_2, 1);

}}




/////////////////2 TRACK 2 ASSOC CALO ANALYSIS
//SELECT EVENTS WHERE BOTH TRACKS HAVE AN ASSOCIATED CALO HIT
if (event_number==34244){
  std::cout<<"DEBUG EVENT 34244 **************************"<<std::endl;

std::cout << "group.size(): " << group.size() << std::endl;
for (size_t i = 0; i < group.size(); ++i) {
    std::cout << "energy_vec[group.at(" << i << ")]: " << energy_vec[group.at(i)] << std::endl;
}

}
if (group.size() == 2 && energy_vec[group.at(0)] != -1 && energy_vec[group.at(1)] != -1) {


//SELECT EVENTS WHERE BAD OM IS ASSOCIATED TO A TRACK
bool are_OMs_bad=false;
if (energy_unusable_vec[group.at(0)]==true || energy_unusable_vec[group.at(1)]==true){
are_OMs_bad=true;}
//std::cout<<"Event number: "<<event_number<<" has a bad OM associated to a track, skipping 2 track selection"<<std::endl;
//SELECT EVENTS WHERE BOTH TRACKS HAVE A UNIQUE CALO HIT ASSOCIATED
if (selection_unqiue_vec.at(group.at(1))==true && selection_unqiue_vec.at(group.at(0))==true){
//SELECT EVENTS WHERE TRACKS HAVE 1 VERTEX ON FOIL
//if (particle_verticies_vec.at(group.at(0)) == 1 && particle_verticies_vec.at(group.at(1)) == 1){

/////////////CALC BASIC PARAMETERS
    double bb_en= energy_vec.at(group.at(0))+energy_vec.at(group.at(1));
    double energy_hit_1 = energy_vec.at(group.at(0));
    double energy_hit_2 = energy_vec.at(group.at(1));
    int om1 = om_num_vec.at(group.at(0));
    int om2 = om_num_vec.at(group.at(1));
    int om1_side = snemo::datamodel::om_gid(om1).get(1);
    int om2_side = snemo::datamodel::om_gid(om2).get(1);
    double bbtavg = (time_vec.at(group.at(0))+time_vec.at(group.at(1)))*0.5;
    double time_om1 = time_vec.at(group.at(0));
    double time_om2 = time_vec.at(group.at(1));
    double bbtdif = time_vec.at(group.at(1))-time_vec.at(group.at(0));
    double_t bbtavg_full_ns = (time_vec.at(group.at(0))+time_vec.at(group.at(1)))*0.5 + current_time_ns; // Convert to picoseconds
    double om_time1=time_vec.at(group.at(0));
    double om_time2=time_vec.at(group.at(1));
    
    // std::cout<<"current time ns : "<<current_time_ns<<" ns"<<std::endl;
    // std::cout<<"bb event time full :     "<<bbtavg_full_ns<<" ns"<<std::endl;
    // std::cout<<"bb_avg time ******: "<<bbtavg_full_ns<<std::endl;

    bb_energy->Fill(bb_en, 1);

    if (bb_en>15){
      log_file<<"muon: "<<event_number<<" Energy: "<<bb_en<<" MeV"<<std::endl;
      muon_veto = true;
      muon_veto_time_ns=current_time_ns;
}


    if (abs(bbtavg_full_ns - neutron_event_time) < 2000000 && bbtavg_full_ns < neutron_event_time){
    bb_energy_before_neutron->Fill(bb_en, 1);}


/////////CALCULATE NUMBER OF RELATED GAMMA TAGS
      int counter_number_dependant_gamma_tags=0;
      std::vector<int> vector_indices_of_gamma_tag;
      int gamma_tags = gamma_tag_energy.size();
      for (int c=0;c<gamma_tag_energy.size();c++){
        if (check_gamma_tag(gamma_tag_time.at(c),bbtavg)==false){
            counter_number_dependant_gamma_tags+=1;
            vector_indices_of_gamma_tag.push_back(c);
    }}
    int real_gamma_tags = counter_number_dependant_gamma_tags;


////////////VERTEX DISTANCE CALC
bool vertex_within_bounds=false;
double difference=1000000;
double vertex_true_x=0;
double vertex_true_y=0;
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
                    vertex_true_x = (pos_i[1]+pos_j[1])*0.5;
                    vertex_true_y = (pos_i[2]+pos_j[2])*0.5;
                }
            }
        }
    }
}



//PLOT VERTEX HIST
vertex_distance_hist->Fill(difference,1);
///////////APPLY VERTEX CUT
    if (vertex_within_bounds==true){

difference = 1000000;
bool delayed_alpha = false;
double delayed_alpha_time_difference=10000000;

// Loop over subsequent groups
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


if (delayed_alpha==true){
  std::cout<<"DELAYED ALPHA in event: "<<event_number<<std::endl;
  std::cout<<"Time difference: "<<delayed_alpha_time_difference<<" ns"<<std::endl;
  std::cout<<"Vertex distance: "<<difference<<" mm"<<std::endl;
}


if (delayed_alpha==false){

/////////////////////PEXT and PINT///////////////////////
    double E[2];           // storage for particle energies [MeV]
    double ESigma[2];      // storage for particle energy sigmas [MeV]    
    double l[2];           // storage for particle track lengths [mm]
    double tExp[2];        // storage for particles calo hit times (experimental) [ns]
    double tExpSigma[2];   // storage for particles calo hit time sigmas [ns]
    double beta[2]; // get_beta()
    double tTOF[2]; // get_tTOF()
    double sigmaTot[2]; // get_sigmaTot()

    for (int i=0;i<2;i++){
        E[i]            = energy_vec.at(group.at(i));
        //ESigma[i]       = energy_vec.at(i)*0.1;
        ESigma[i]       = getSigmaEnergy(energy_vec.at(group.at(i)),this_is_data);
        l[i]            = track_length_vec.at(group.at(i));
        tExp[i]         = time_vec.at(group.at(i));
        //tExpSigma[i]    = time_vec.at(i)*0.1;
        tExpSigma[i]    = getSigmaTime(energy_vec.at(group.at(i)),this_is_data);
      //  std::cout<<"SigmaTime = "<<tExpSigma[i]<<" ns"<<std::endl;
        beta[i]         = get_beta(E[i]);             // sqrt(_E * (_E + 2 * m_e)) / (_E + m_e)
        tTOF[i]         = get_tTOF(l[i], beta[i]);    // _l / (_beta * Constants::LIGHT_SPEED)
        sigmaTot[i]     = get_sigmaTot(tTOF[i], tExpSigma[i], E[i], ESigma[i]);
       // std::cout<<Constants::LIGHT_SPEED<<std::endl;

    }

/////////PINT/PEXT CALC
    double chi2int = get_chi2_int(tExp, l, beta, sigmaTot) ; // ( (tExp2 - l2/(beta2 * c )) - (tExp1 - l1/(beta1 * c )) )^2 / ( sigmaTot1 + sigmaTot2 )
    double Pint = TMath::Prob(chi2int, 1); // returns 1 - P(a,x)
    double chi2ext = get_chi2_ext(tExp, l, beta, sigmaTot) ; // ( (tExp2 - l2/(beta2 * c )) - (tExp1 - l1/(beta1 * c )) )^2 / ( sigmaTot1 + sigmaTot2 )
    double Pext = TMath::Prob(chi2ext, 1); // returns 1 - P(a,x)


/////////CALCULATE BASIC INTERNAL/EXTERNAL PARAMERTERS
    track_length_vs_delta_t->Fill(bbtdif,l[0]+l[1],1);
    tof_vs_delta_t->Fill(bbtdif,tTOF[0],1);
    tof_vs_delta_t->Fill(bbtdif,tTOF[1],1);
    beta_vs_delta_t->Fill(bbtdif,beta[0],1);
    beta_vs_delta_t->Fill(bbtdif,beta[1],1);
 

    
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

  if (normal_order==true){
    delta_text = (tTOF[1]+tTOF[0])-((time_vec.at(group.at(1))-time_vec.at(group.at(0))));
    delta_tint = (tTOF[1]-tTOF[0])-((time_vec.at(group.at(1))-time_vec.at(group.at(0))));
    }
  else {
    delta_text = (tTOF[0]+tTOF[1])-((time_vec.at(group.at(0))-time_vec.at(group.at(1))));
    delta_tint = -((tTOF[0]-tTOF[1])-((time_vec.at(group.at(0))-time_vec.at(group.at(1)))));
  }


    delta_the_exp_ext->Fill(tTOF[1]+tTOF[0],bbtdif,1);
    delta_the_exp_int->Fill(tTOF[1]-tTOF[0],bbtdif,1);

    

/////////////FILLS BASIC HISTS
    delta_text_hist->Fill(delta_text,1);
    delta_tint_hist->Fill(delta_tint,1);
    internal_external_basic_plots->Fill(delta_tint,delta_text,1);
    Pext_hist->Fill(Pext);
    Pint_hist->Fill(Pint);
    Pint_Pext_hist->Fill(Pint,Pext);
    Pint_deltat_hist->Fill(Pint,time_vec.at(group.at(0))-time_vec.at(group.at(1)));
    Pext_deltat_hist->Fill(Pext,time_vec.at(group.at(0))-time_vec.at(group.at(1)));
    bb_pext_hist->Fill(Pext,bb_en,1);
    bb_energy_vertex_cut->Fill(bb_en, 1);




        if (abs(bbtavg_full_ns - neutron_event_time) < 2000000 && bbtavg_full_ns < neutron_event_time){
    bb_energy_vertex_cut_before_neutron->Fill(bb_en, 1);}

    if (om1>0){
    om_bb_spec_hists[om1]->Fill(energy_hit_1, 1);}
    if (om2>0){
    om_bb_spec_hists[om2]->Fill(energy_hit_2, 1);}

///////CALC BASIC INTERNAL/EXTERNAL CUTS
bool internal_event=false;
bool external_event=false;
if (delta_text<5 && delta_text>1.5 && delta_tint>-1.2 && delta_tint<1.2){
internal_event=true;
}
if (internal_event==false && delta_text<1.2 && delta_text>-6){
external_event=true;
}


////////////GAMMA TAG 0 CUT
    if (real_gamma_tags==0){
    bb_time_vertex_gamma_tag_0_cut->Fill(bbtdif, 1);
    bb_energy_time_2D_vertex_cut->Fill(bbtdif,bb_en,1);
    bb_energy_PEXT_PINT_3D_vertex_cut->Fill(bb_en, Pext, Pint, 1);}

    if (internal_event==true && are_OMs_bad==false && real_gamma_tags==0){//if (Pext<0.01 && Pint>0.04)
      bb_energy_vertex_gamma_tag_0_intBASIC_cut->Fill(bb_en, 1);
    }

/////////////APPLY INTERNAL EVENT CUT
   // if (Pext<0.01 && Pint>0.04){
      if (abs(bbtdif)<1.5){
       //if (internal_event==true){

////////////////////PAIR PRODUCTION CUTS
                    if (event_is_pair_production==true){

            //std::cout << "PAIR PRODUCTION EVENT DETECTED IN EVENT: " << event_number << std::endl;
            // std::cout << "Output x: " << vertex_true_x << std::endl;
            // std::cout << "Output y: " << vertex_true_y << std::endl;
            // std::cout << "Long term vertex y: " << long_term_vertex_coord.y() << std::endl;
            // std::cout << "Long term vertex z: " << long_term_vertex_coord.z() << std::endl;

            double dx = vertex_true_x - long_term_vertex_coord.y();
            double dy = vertex_true_y - long_term_vertex_coord.z();
            double distance_ = std::sqrt(dx * dx + dy * dy);

            

            if (distance_<100){
              event_is_pair_production_vertex_check=true;
              std::cout<<"PAIR PRODUCTION VERTEX EVENT CONFIRMED IN EVENT: "<<event_number<<std::endl;
              std::cout << "Distance between (x, y) positions: " << distance_ << std::endl;
            }
            
          }




bb_energy_vertex_int_BADom_BADg_cut->Fill(bb_en, 1);

/////////////PLOTS WITHOUT GOOD GAMMA COUNTING
        if (gamma_tag_energy.size()==0){
      bb_energy_vertex_gamma_tag_0_int_BADom_BADg_cut->Fill(bb_en, 1);
    }

/////////////PLOTS WITHOUT BAD OMCUTS
    if (real_gamma_tags==0){
      bb_energy_vertex_gamma_tag_0_int_BADom_cut->Fill(bb_en, 1);
    }


      if (are_OMs_bad==false){
      
          bb_energy_vertex_int_cut->Fill(bb_en, 1);
////////////APPLY GAMMA TAG CUT
    if (real_gamma_tags==0){
///////////FIND THE EXTRA GAMMA TAG EVENTS AND PLOT THEIR TIME
        if (gamma_tag_energy.size()!=0){
          for (int w=0;w<gamma_tag_energy.size();w++){
            gamma_tag_time_no_real_gamma_int->Fill(gamma_tag_time.at(w)-bbtavg, 1);
          }}

          bb_energy_vertex_gamma_tag_0_int_cut->Fill(bb_en, 1);

           if (muon_veto==true && muon_veto_time_ns!=current_time_ns){
            bb_int_after_muon->Fill(bb_en, 1);
            }


          if (event_is_pair_production_vertex_check==true){ 
            bb_energy_vertex_gamma_tag_0_int_pptruth_cut->Fill(bb_en, 1);}


              if (om1_side==0 && om2_side==0){
              bb_energy_vertex_int_it_it_cut->Fill(bb_en, 1);
                  }
            if (om1_side==1 && om2_side==1){
              bb_energy_vertex_int_fr_fr_cut->Fill(bb_en, 1);
                  }
            if (om1_side!=om2_side){
              bb_energy_vertex_int_fr_it_cut->Fill(bb_en, 1);
                  }

////////////////////PAIR PRODUCTION CUTS


          
          log_file<<event_number<<std::endl;
////////////APPLY 300 KeV MIN CALO CUT
    if (energy_vec.at(0)>0.3 && energy_vec.at(1)>0.3){
          bb_energy_vertex_gamma_tag_0_int_300mincalo_cut->Fill(bb_en, 1);
          
////////////APPLY NO PTD CALOS CUT
    if (supressed_calo_hits==false){
          bb_energy_vertex_gamma_tag_0_int_300mincalo_noptdcalos_cut->Fill(bb_en, 1);//EQUIVILANT TO PREVIOUS ANALYSIS CUT IN THOERY - TURNS OUT TO NOT BE TRUE AS CALOS ARE CUT TWICE
    }}}
    
////////////APPLY GAMMA TAG 1 CUT
      if (real_gamma_tags==1){
          gamma_tag_vertex_gamma_tag_1_int_cut->Fill(gamma_tag_energy.at(vector_indices_of_gamma_tag.at(0)), 1);
          bb_energy_vertex_gamma_tag_1_int_cut->Fill(bb_en, 1);


  //////PAIR PRODUCTION PLOTS
double gamma_tag_time_value = gamma_tag_time.at(vector_indices_of_gamma_tag.at(0));
int gamma_tag_side = snemo::datamodel::om_gid(gamma_tag_omnum_vec.at(vector_indices_of_gamma_tag.at(0))).get(1);
double time_difference_g_bb = bbtavg-gamma_tag_time_value;
double gamma_tag_energy_value = gamma_tag_energy.at(vector_indices_of_gamma_tag.at(0));

  //IT-IT PLOTS
  if (om1_side==0 && om2_side==0 && gamma_tag_side == 1){//it side om french side gamma tag
    gamma_tag_vertex_gamma_tag_1_int_cut_energy_vs_time_it_it->Fill(gamma_tag_energy_value, time_difference_g_bb, 1);
  if (time_difference_g_bb<-3 && gamma_tag_energy_value<0.6){
    bb_energy_vertex_gamma_tag_1_int_epair_cut_it_it->Fill(bb_en, 1);
                          if (event_is_pair_production_vertex_check==true){ 
            bb_energy_vertex_gamma_tag_1_int_epair_cut_it_it_truth_pp->Fill(bb_en, 1);}
  }
  }

  //FR-FR PLOTS
  if (om1_side==1 && om2_side==1 && gamma_tag_side == 0){//it side om french side gamma tag
    gamma_tag_vertex_gamma_tag_1_int_cut_energy_vs_time_fr_fr->Fill(gamma_tag_energy_value, time_difference_g_bb, 1);
  if (time_difference_g_bb<-3 && gamma_tag_energy_value<0.6){
    bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_fr->Fill(bb_en, 1);
                      if (event_is_pair_production_vertex_check==true){ 
            bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_fr_truth_pp->Fill(bb_en, 1);}
  }
  }

//FR-IT PLOTS
  if (om1_side!=om2_side){
    gamma_tag_vertex_gamma_tag_1_int_cut_energy_vs_time_fr_it->Fill(gamma_tag_energy_value, time_difference_g_bb, 1);
  if (time_difference_g_bb<-3 && gamma_tag_energy_value<0.6){
    bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_it->Fill(bb_en, 1);
    bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_it_vs_gamma_side->Fill(bb_en,gamma_tag_side, 1);
                  if (event_is_pair_production_vertex_check==true){ 
            bb_energy_vertex_gamma_tag_1_int_epair_cut_fr_it_truth_pp->Fill(bb_en, 1);}
  }
      }

////OLD GAMMA TAG PLOTS
gamma_tag_vertex_gamma_tag_1_int_cut_energy_vs_time->Fill(gamma_tag_energy.at(vector_indices_of_gamma_tag.at(0)), bbtavg-gamma_tag_time.at(vector_indices_of_gamma_tag.at(0)), 1);
  
  if (gamma_tag_time.at(vector_indices_of_gamma_tag.at(0))>time_vec.at(group.at(0)) && gamma_tag_time.at(vector_indices_of_gamma_tag.at(0))>time_vec.at(group.at(1))){
    gamma_tag_vertex_gamma_tag_1_int_epair_cut->Fill(gamma_tag_energy.at(vector_indices_of_gamma_tag.at(0)), 1);
    if (gamma_tag_energy.at(vector_indices_of_gamma_tag.at(0))<0.6){
      bb_energy_vertex_gamma_tag_1_int_epair_cut->Fill(bb_en, 1);
    }
  }}




      if (real_gamma_tags==0){
     
///////////////STANDARD INTERNAL BB EVENT OUTPUT
    std::cout << "----------------------event_number: "<<event_number<<"-----------------------"<<std::endl;

std::cout << "=== EVENT GROUP " << grouped_event_number + 1 << " ===" << std::endl;
std::cout << "Found " << grouped_events.size() << " independent events.\n" << std::endl;

  std::cout << "Gamma tag: "<<std::endl;
  for (size_t i = 0; i < gamma_tag_time.size(); ++i) {
      std::cout << "--GAMMA-- " << i << std::endl;
      std::cout << "time: " << gamma_tag_time[i] << std::endl;
      std::cout << " energy: " << gamma_tag_energy[i] << std::endl;
  }
  std::cout << std::endl;
  std::cout << "Associated hit "<<std::endl;
  for (size_t i = 0; i < group.size(); ++i) {
      std::cout << "--TRACK-- " << i << std::endl;
      std::cout << "time: " << time_vec[group.at(i)] << std::endl;
      std::cout << "energy: " << energy_vec[group.at(i)] << std::endl;
      std::cout << "track_length: " << track_length_vec[group.at(i)] << std::endl;
      std::cout << "vertex_pos: (" << vertex_posx_vec[group.at(i)] << ", " << vertex_posy_vec[group.at(i)] << ", " << vertex_posz_vec[group.at(i)] << ") " << std::endl;
      std::cout << "first_direction: (" << first_direction_vec[group.at(i)].x() << ", " << first_direction_vec[group.at(i)].y() << ", " << first_direction_vec[group.at(i)].z() << ") " << std::endl;
      std::cout<<"Pext = "<<Pext<<std::endl;
      std::cout<<"Pint = "<<Pint<<std::endl;
      std::cout<<"difference = "<<difference<<std::endl;
      std::cout<<"Tracks didnt had multi-fit: "<<tracker_hits_unique_event_value<<std::endl;
      //std::cout<<"Particle vertex count: "<<particle_verticies_vec.at(group.at(i))<<std::endl;
      std::cout<<"One of the tracks has more than 1 hit: "<<track_has_2_calos<<std::endl;
      std::cout<<"surpressed calo hits "<<supressed_calo_hits<<std::endl;

    std::cout<<"current time ns : "<<current_time_ns<<" ns"<<std::endl;
    std::cout<<"bb event time full :     "<<bbtavg_full_ns<<" ns"<<std::endl;
    std::cout<<"bb_avg time ******: "<<bbtavg_full_ns<<std::endl;

  }
  std::cout << std::endl;

    }}}//END OF INTERNAL EVENT CUT


//////////////APPLY EXTERNAL EVENT CUT
    if (Pint<0.04 && real_gamma_tags==0 && are_OMs_bad==false){
      bb_energy_vertex_gamma_tag_0_extPINT_cut->Fill(bb_en, 1);
    }
    //if (external_event==true){//
    if (abs(bbtdif)>2){//


 if (are_OMs_bad==false){
bb_energy_vertex_ext_cut->Fill(bb_en, 1);

if (muon_veto==true && muon_veto_time_ns!=current_time_ns){
  bb_ext_after_muon->Fill(bb_en, 1);
}

if (bb_en>5){
  log_file << std::fixed << std::setprecision(2);
  log_file<<"neutron_BG_event "<<event_number<<" time(ns) "<<bbtavg_full_ns<<" energy(mev) "<<bb_en<<std::endl;
}

  log_file << std::fixed << std::setprecision(2);
  log_file<<"2trackext_event "<<event_number<<" time(ns) "<<bbtavg_full_ns<<" energy(mev) "<<bb_en<<std::endl;

      bb_VERTEX_vertex_ext_cut->Fill(vertex_true_x,vertex_true_y, 1);

    //SPLIT GEOMETRY PLOTS
    if (om1_side==0 && om2_side==0){
      bb_energy_vertex_ext_it_it_cut->Fill(bb_en, 1);
      bb_VERTEX_vertex_ext_it_it_cut->Fill(vertex_true_x,vertex_true_y, 1);
      bb_calo_vertex_ext_it_it_cut->Fill(om1, 1);
      bb_calo_vertex_ext_it_it_cut->Fill(om2, 1);
          }
    if (om1_side==1 && om2_side==1){
      bb_energy_vertex_ext_fr_fr_cut->Fill(bb_en, 1);
      bb_VERTEX_vertex_ext_fr_fr_cut->Fill(vertex_true_x,vertex_true_y, 1);
      bb_calo_vertex_ext_fr_fr_cut->Fill(om1, 1);
      bb_calo_vertex_ext_fr_fr_cut->Fill(om2, 1);
          }

    bool fr_it_cond_1 = (om1_side==1 && om2_side==0 && time_om2>time_om1);
    bool fr_it_cond_2 = (om1_side==0 && om2_side==1 && time_om2<time_om1);
    bool it_fr_cond_1 = (om1_side==1 && om2_side==0 && time_om2<time_om1);
    bool it_fr_cond_2 = (om1_side==0 && om2_side==1 && time_om2>time_om1);

    if (fr_it_cond_1 || fr_it_cond_2){
      bb_energy_vertex_ext_fr_it_cut->Fill(bb_en, 1);
      bb_VERTEX_vertex_ext_fr_it_cut->Fill(vertex_true_x,vertex_true_y, 1);
      bb_calo_vertex_ext_fr_it_cut->Fill(om1, 1);
      bb_calo_vertex_ext_fr_it_cut->Fill(om2, 1);
          }

    if (it_fr_cond_1 || it_fr_cond_2){
      bb_energy_vertex_ext_it_fr_cut->Fill(bb_en, 1);
      bb_VERTEX_vertex_ext_it_fr_cut->Fill(vertex_true_x,vertex_true_y, 1);
      bb_calo_vertex_ext_it_fr_cut->Fill(om1, 1);
      bb_calo_vertex_ext_it_fr_cut->Fill(om2, 1);
          }






      


for (size_t g = 0; g < gamma_event_time.size(); ++g) {
    double time_diff = bbtavg_full_ns - gamma_event_time.at(g) ;
    if (time_diff > 5000000) {
        gamma_event_time.erase(gamma_event_time.begin() + g);
        --g;
    }
}


if (bb_en > 5 && bb_en < 10) {
    for (size_t g = 0; g < gamma_event_time.size(); ++g) {
        double time_diff = bbtavg_full_ns - gamma_event_time.at(g) ;
        time_difference_between_gamma_and_capture->Fill(time_diff);
        time_difference_between_gamma_and_capture_lin->Fill(time_diff);
    }
}

for (size_t g = 0; g < gamma_event_time.size(); ++g) {
        double time_diff = bbtavg_full_ns - gamma_event_time.at(g) ;
        time_difference_between_gamma_and_any->Fill(time_diff);
        time_difference_between_gamma_and_any_lin->Fill(time_diff);
}


for (size_t g = 0; g < gamma_event_time.size(); ++g) {
    double time_diff = bbtavg_full_ns - gamma_event_time.at(g) ;
    if (time_diff < 1000000 && time_diff > 1000) {
    bb_energy_vertex_ext_after_gamma_cut->Fill(bb_en,1);
    break;}
}


if (bb_en>3 && bb_en<4.2){
gamma_event_time.push_back(bbtavg_full_ns);
//std::cout<<"Pushing back gamma event"<<std::endl;
}






if (bb_en > 5 && bb_en < 10) {
    for (size_t i = 0; i < real_gamma_tags; ++i) {
        gamma_tag_neutron_BG->Fill(gamma_tag_energy.at(vector_indices_of_gamma_tag.at(i)), 1);
    }
}

if (bb_en > 5 && bb_en < 6) {
    for (size_t i = 0; i < real_gamma_tags; ++i) {
        gamma_tag_neutron_BG_5_6->Fill(gamma_tag_energy.at(vector_indices_of_gamma_tag.at(i)), 1);
    }
    if (real_gamma_tags==1){
        gamma_tag_1_gamma_neutron_BG_5_6->Fill(gamma_tag_energy.at(vector_indices_of_gamma_tag.at(0)), 1);
        gamma_tag_1_gamma_neutron_BG_5_6_time_vs_energy->Fill(gamma_tag_energy.at(vector_indices_of_gamma_tag.at(0)), bbtavg-gamma_tag_time.at(vector_indices_of_gamma_tag.at(0)), 1);

        if (gamma_tag_time.at(vector_indices_of_gamma_tag.at(0))<(bbtavg-1)){
        gamma_tag_1_gamma_neutron_BG_5_6_timecut->Fill(gamma_tag_energy.at(vector_indices_of_gamma_tag.at(0)), 1);}
    
    
  
    
    
    }
}

if (bb_en > 3.5 && bb_en < 4.5) {
    for (size_t i = 0; i < real_gamma_tags; ++i) {
        gamma_tag_gamma_BG_35_45->Fill(gamma_tag_energy.at(vector_indices_of_gamma_tag.at(i)), 1);
    }
    if (real_gamma_tags==1){
        gamma_tag_1_gamma_gamma_BG_35_45->Fill(gamma_tag_energy.at(vector_indices_of_gamma_tag.at(0)), 1);
    }
}


}


/////////////PLOTS WITHOUT GOOD GAMMA COUNTING
        if (gamma_tag_energy.size()==0){
      bb_energy_vertex_gamma_tag_0_ext_BADom_BADg_cut->Fill(bb_en, 1);
    }

/////////////PLOTS WITHOUT BAD OMCUTS
    if (real_gamma_tags==0){
      bb_energy_vertex_gamma_tag_0_ext_BADom_cut->Fill(bb_en, 1);
    }


        if (are_OMs_bad==false){
/////////////APPLY GAMMA TAG CUT
    if (real_gamma_tags==0){
      bb_energy_vertex_gamma_tag_0_ext_cut->Fill(bb_en, 1);
    }
/////////////APPLY GAMMA TAG 1 CUT
    if (real_gamma_tags==1){
      bb_energy_vertex_gamma_tag_1_ext_cut->Fill(bb_en, 1);
      gamma_tag_vertex_gamma_tag_1_ext_cut->Fill(gamma_tag_energy.at(vector_indices_of_gamma_tag.at(0)), 1);
      gamma_tag_1_time_bbavg_vertex_gamma_tag_1_ext_cut->Fill(bbtavg-gamma_tag_time.at(vector_indices_of_gamma_tag.at(0)), 1);
    }
  if (gamma_tag_energy.size()==1){
    gamma_tag_1_time_bbavg_vertex_gamma_tag_1_ext_cut_fake->Fill(bbtavg-gamma_tag_time.at(0), 1);
    gamma_tag_1_time_bbavg_vertex_gamma_tag_1_ext_cut_fake_vs_bb_en->Fill(bbtavg-gamma_tag_time.at(0),bb_en, 1);
    gamma_tag_1_time_bbavg_vertex_gamma_tag_1_ext_cut_fake_vs_gamma_en->Fill(bbtavg-gamma_tag_time.at(0),gamma_tag_energy.at(0), 1);
    }

for (size_t g = 0; g < gamma_tag_time.size(); ++g) {
    gamma_tag_1_time_bbavg_vertex_gamma_tag_n_ext_cut_fake->Fill(bbtavg-gamma_tag_time.at(g), 1);
    gamma_tag_1_time_bbavg_vertex_gamma_tag_n_ext_cut_fake_vs_bb_en->Fill(bbtavg-gamma_tag_time.at(0),bb_en, 1);
    gamma_tag_1_time_bbavg_vertex_gamma_tag_n_ext_cut_fake_vs_gamma_en->Fill(bbtavg-gamma_tag_time.at(0),gamma_tag_energy.at(0), 1);
}


/////////////APPLY GAMMA TAG 2 CUT
    if (real_gamma_tags==2){
      bb_energy_vertex_gamma_tag_2_ext_cut->Fill(bb_en, 1);
      gamma_tag_vertex_gamma_tag_2_ext_cut->Fill(gamma_tag_energy.at(vector_indices_of_gamma_tag.at(0)), 1);
      gamma_tag_vertex_gamma_tag_2_ext_cut->Fill(gamma_tag_energy.at(vector_indices_of_gamma_tag.at(1)), 1);
      gamma_tag_2_time_bbavg_vertex_gamma_tag_2_ext_cut->Fill(bbtavg-gamma_tag_time.at(vector_indices_of_gamma_tag.at(0)), 1);
      gamma_tag_2_time_bbavg_vertex_gamma_tag_2_ext_cut->Fill(bbtavg-gamma_tag_time.at(vector_indices_of_gamma_tag.at(1)), 1);
    }
/////////////APPLY GAMMA TAG 3 CUT
    if (real_gamma_tags==3){
      bb_energy_vertex_gamma_tag_3_ext_cut->Fill(bb_en, 1);
      gamma_tag_vertex_gamma_tag_3_ext_cut->Fill(gamma_tag_energy.at(vector_indices_of_gamma_tag.at(0)), 1);
      gamma_tag_vertex_gamma_tag_3_ext_cut->Fill(gamma_tag_energy.at(vector_indices_of_gamma_tag.at(1)), 1);
      gamma_tag_vertex_gamma_tag_3_ext_cut->Fill(gamma_tag_energy.at(vector_indices_of_gamma_tag.at(2)), 1);
      gamma_tag_3_time_bbavg_vertex_gamma_tag_3_ext_cut->Fill(bbtavg-gamma_tag_time.at(vector_indices_of_gamma_tag.at(0)), 1);
      gamma_tag_3_time_bbavg_vertex_gamma_tag_3_ext_cut->Fill(bbtavg-gamma_tag_time.at(vector_indices_of_gamma_tag.at(1)), 1);
      gamma_tag_3_time_bbavg_vertex_gamma_tag_3_ext_cut->Fill(bbtavg-gamma_tag_time.at(vector_indices_of_gamma_tag.at(2)), 1);
      if (bb_en>5){
        std::cout << "--------**************************--------------HIGH ENERGY 3 GAMMA TAG EVENT: "<<event_number<<"---****************--------------------"<<std::endl;
      }
    }

    
    }}}}
}}//}


      }
  

////////////////////////////////////////////////
  event_number++;
  return dpp::base_module::PROCESS_SUCCESS;
}