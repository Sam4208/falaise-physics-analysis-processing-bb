#include <bayeux/dpp/chain_module.h>
#include <falaise/snemo/datamodels/precalibrated_data.h>
#include <falaise/snemo/datamodels/calibrated_data.h>
#include <falaise/snemo/datamodels/particle_track_data.h>
#include <falaise/snemo/datamodels/event_header.h>
#include <falaise/snemo/datamodels/tracker_trajectory_solution.h>
#include <falaise/snemo/datamodels/tracker_trajectory_data.h>
#include <falaise/snemo/datamodels/tracker_clustering_data.h>
#include <falaise/snemo/datamodels/tracker_cluster.h>
#include <falaise/snemo/datamodels/unified_digitized_data.h>
#include <bayeux/mctools/base_step_hit.h>
#include <bayeux/mctools/simulated_data.h>
#include "TFile.h"
#include "TTree.h"
#include <vector>
#include <string>
#include "TLatex.h"
#include "TVector3.h"
#include "TSystem.h"
#include <iostream>
#include <sstream>
#include <fstream>
#include <iterator>
#include <cmath>
#include <random>
#include <TH1.h> 
#include <TH2D.h> 
#include <TGraph.h>
#include <vector>
#include <algorithm>
#include <cstddef>
#include <falaise/snemo/datamodels/geomid_utils.h>
#include <falaise/snemo/datamodels/gg_track_utils.h>

#include "CLHEP/Units/SystemOfUnits.h"

const double CALO_ADC2MV = 2500./4096; // in mV/tick
const double CALO_SAMPLING_PERIOD_NS = 0.390625; // in ns
const double CALO_TDC2SEC = 6.25E-9; // in seconds
const double TRACKER_TDC2SEC = 12.5E-9; // in seconds
const double TRACKER_TDC2nSEC = 12.5; // in seconds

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

  // Event processing function
  dpp::chain_module::process_status process (datatools::things & event);
  
private:
  int  ptd_event_counter;
  int cellules_non_associated;
  bool ptd_details, has_an_electron_and_positron, has_SD_electron_and_positron, has_SD_two_electrons, opposite_side_e_gamma, same_side_elec, same_cluster_elec, has_a_same, ttd_details, udd_calo_details, udd_tracker_details;
  int event_number;
  int  cd_event_counter;
  bool cd_calo_details;
  bool cd_tracker_details;
  int64_t start_time_seconds;
  int64_t start_time_ps;
  
  ofstream log_file;
  TFile *save_file;

  //CD
  TH1D* calo_energy_all_cd;
  TH1D* z_hits_cd_hist;

  //PTD
  TH2D* angle_vs_plasma_prop_time;
  TH1D* z_hits_1track_ptd_hist;
  TH1D* z_hits_1track_low_angle_ptd_hist;
  TH1D* z_hits_1track_ptd_hist_energy_cut;
  TH1D* hist_1d_verex_z_ptd;
  TH2D* hist_2d_vertex_positions_ptd;

  /////////NEW 04/2026//////////
  TH2D* t5_vs_height;
  TH2D* t6_vs_height;
  TH1D* t5_source_hist;
  TH1D* t6_source_hist;
  




  vector<TH2D*> t5_t6_hist_vec;
  vector<TH1D*> t5_t6_hist_1d_vec;

  TH1D* calo_energy_1track_ptd;
  TH1D* z_rec_z_track;
  TH1D* plasma_prop_time;
  TH2D* plasma_prop_time_vs_z;
  TH1D* z_z_corrected;
  TH1D* z_rec_z_track_corrected;

  TH2D* plasma_prop_time_vs_angle;

  

  int counter_lost_cd;
  int counter_lost_cd_all_ts;
  int counter_lost_cd_top_ts;
  int counter_lost_cd_bot_ts;
  int counter_lost_cd_top_bot_ts;

  double_t time_last_hit[2034];

  double z_last_hit[2034];

  //Individual Cell Hists

  std::vector<TH1D*> z_hits_1track_low_angle_ptd_hist_per_cell;
  std::vector<TH2D*> plasma_prop_times_vs_last_hit_time_per_cell;
  std::vector<TH2D*> angle_vs_plasma_prop_time_cell;

  //Plasma Prop Time Plots for individual cell hits
  std::vector<TH1D*> plasma_prop_times_per_cell;
  std::vector<TH1D*> plasma_prop_angle_vary_per_cell;
  std::vector<TH1D*> plasma_prop_drifttime_vary_per_cell;
  std::vector<TH1D*> plasma_prop_deadtime_vary_per_cell;
  std::vector<TH1D*> plasma_prop_height_vary_per_cell;
  std::vector<TH1D*> plasma_prop_all_cut_per_cell;
  std::vector<TH2D*> drift_time_vs_height_per_cell;
  std::vector<TH2D*> plasma_prop_vs_drift_per_cell;

  TH1D* plasma_prop_times_per_cell_90;
  TH1D* plasma_prop_all_cut_per_cell_90;
  TH1D* plasma_prop_angle_vary_per_cell_90;
  TH1D* plasma_prop_drifttime_vary_per_cell_90;
  TH1D* plasma_prop_deadtime_vary_per_cell_90;
  TH1D* plasma_prop_height_vary_per_cell_90;

  TH2D* plasma_prop_vs_angle_cell_90;
  TH2D* plasma_prop_vs_height_cell_90;
  TH2D* plasma_prop_vs_drift_cell_90;
  TH2D* plasma_prop_vs_dead_cell_90;

  std::vector<TH2D*> plasma_prop_time_neighbour_cells;
  
  
  int counter_tracks_per_event[16] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
  

bool check_bounds(double value, double bounds[2]){

if (value>bounds[0] && value<bounds[1]){
  return true;
} else {
  return false;}
}


bool cells_next_to_each_other(int id_udd, std::vector<int> ids_ptd){

 const auto gid_udd = snemo::datamodel::gg_gid(id_udd,true);

 int side_udd = gid_udd.get(1);
 int row_udd = gid_udd.get(2);
 int column_udd = gid_udd.get(3);

for (int i=0;i<ids_ptd.size();i++){

 const auto gid_ptd = snemo::datamodel::gg_gid(ids_ptd.at(i),true);

 int side_ptd = gid_ptd.get(1);
 int row_ptd = gid_ptd.get(2);
 int column_ptd = gid_ptd.get(3);

 if (side_udd==side_ptd){
  if (abs(row_udd-row_ptd)<2 && abs(column_udd-column_ptd)<2){
    return true;
  }}}
 return false;
 }


void calc_number_cells_active_in_same_event(int tracker_id, double_t time_last_hit_ptd[2034],double_t time_of_anode_ts_from_run_start,double_t anode_ts,double_t anode_times_for_this_event[2034], int& direc_cells_active, int& edge_cells_active){

  //get cells directly next to the cell
  geomtools::geom_id gid = snemo::datamodel::gg_gid(tracker_id);
  int side = gid.get(1); //side
  int row = gid.get(2); //row
  int column = gid.get(3); //column

  std::vector<int> neighboring_cells;
  for (int dr = -1; dr <= 1; ++dr) {
      for (int dc = -1; dc <= 1; ++dc) {
          if (dr == 0 && dc == 0) continue; // Skip the cell itself
          if (abs(dr)+abs(dc)>1) continue; //skip diagnals
            int neighbor_row = row + dr;
            int neighbor_column = column + dc;
            // Ensure row and column are within valid bounds
            if (neighbor_row >= 0 && neighbor_row < 9 && neighbor_column >= 0 && neighbor_column < 113) {
                int cell_num = side*1017 + neighbor_column*9 + neighbor_row;
                  if (time_of_anode_ts_from_run_start-time_last_hit_ptd[cell_num]<200 || abs(anode_times_for_this_event[cell_num]-anode_ts)<200){
                      direc_cells_active+=1;
                  }
          }
      }
  }
}


void initialise_cell_histograms(std::vector<TH1D*>& hist_vec, std::string base_name, int number, int low, int high){ 
    // Initialize the vector of histograms
 hist_vec.reserve(2034); // Reserve space for 20 histograms

  int numHistograms=2034;
    // Initialize histograms in a separate loop
    for (int i = 0; i < numHistograms; ++i) {
        // Create a unique name and title for each histogram
        std::string name = base_name + std::to_string(i);
        std::string title = base_name + std::to_string(i);
        TH1D* hist = new TH1D(name.c_str(), title.c_str(), number, low, high);
        hist_vec.push_back(hist);
    }}

void initialise_cell_histograms(std::vector<TH2D*>& hist_vec, std::string base_name, int number, int low, int high,int number2, int low2, int high2){ 
    // Initialize the vector of histograms
 hist_vec.reserve(2034); // Reserve space for 20 histograms

  int numHistograms=2034;
    // Initialize histograms in a separate loop
    for (int i = 0; i < numHistograms; ++i) {
        // Create a unique name and title for each histogram
        std::string name = base_name + std::to_string(i);
        std::string title = base_name  + std::to_string(i);
        TH2D* hist = new TH2D(name.c_str(), title.c_str(), number, low, high,number2, low2, high2);
        hist_vec.push_back(hist);
    }}

// Function to sort two vectors (time and energy) based on the time vector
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


void plot_x_bin_averages(TGraph*& graph, TH2* mass_hist) {
    if (!mass_hist) {
        std::cerr << "Error: mass_hist is null!" << std::endl;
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

double calculate_angle_to_z_axis(const double x1, const double y1, const double z1,
                                  const double x2, const double y2, const double z2) {
    // Calculate the direction vector of the line
    double vx = x2 - x1;
    double vy = y2 - y1;
    double vz = z2 - z1;

    // Calculate the magnitude of the direction vector
    double magnitude = std::sqrt(vx * vx + vy * vy + vz * vz);

    // Normalize the direction vector
    double normalized_vz = vz / magnitude;

    // Calculate the angle to the z-axis using the dot product
    // The z-axis direction vector is (0, 0, 1), so the dot product simplifies to normalized_vz
    double angle = std::acos(normalized_vz); // Angle in radians

    return angle; // Return the angle in radians
}

double calculate_z(double x, double y, 
                   const double x1, const double y1, const double z1, 
                   const double x2, const double y2, const double z2) {
    // Calculate the direction vector from two points
    double vx = x2 - x1;
    double vy = y2 - y1;
    double vz = z2 - z1;

    // Calculate parameter t using x and y
    double t_x = (x - x1) / vx;
    double t_y = (y - y1) / vy;

    // Ensure t_x and t_y are consistent (optional check)
    if (std::abs(t_x - t_y) > 1e-6) {
        //std::cerr << "Warning: Inconsistent t values for x and y!" << std::endl;
    }

    // Use t_x (or t_y) to calculate z
    double z = z1 + t_x * vz;
    return z*0.1;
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
  save_file = new TFile("analysis_output.root", "RECREATE");
  log_file.open("output_events.txt");
  start_time_seconds=0;
  start_time_ps=0;

  //Counters - for missed calo hits
  counter_lost_cd=0;
  counter_lost_cd_all_ts=0;
  counter_lost_cd_top_ts=0;
  counter_lost_cd_bot_ts=0;
  counter_lost_cd_top_bot_ts=0;

  //Local memory values for individual cells
  for (int i = 0; i < 2034; ++i) {
      time_last_hit[i] = 0;
  }

  //Local memory values for individual cells
  for (int i = 0; i < 2034; ++i) {
      z_last_hit[i] = -1000.0;
  }

  //CD BANK PLOTS
  calo_energy_all_cd = new TH1D("calo_energy_all_cd", "calo_energy_all_cd", 100, 0, 6);
  z_hits_cd_hist = new TH1D("z_hits_cd_hist", "z_hits_cd_hist", 5000, -200, 200);

  t5_vs_height = new TH2D("t5_vs_height", "t5_vs_height", 500, -1, 1,500, 0 , 70000);
  t6_vs_height = new TH2D("t6_vs_height", "t6_vs_height", 500, -1, 1,500, 0 , 70000);
  t5_source_hist = new TH1D("t5_source_hist", "t5_source_hist", 1000, 0 , 70000);
  t6_source_hist = new TH1D("t6_source_hist", "t6_source_hist", 1000, 0 , 70000);

  //PTD BANK PLOTS
  //calo
  calo_energy_1track_ptd = new TH1D("calo_energy_1track_ptd", "calo_energy_1track_ptd", 100, 0, 6);
  //track
  hist_1d_verex_z_ptd = new TH1D("hist_1d_verex_z_ptd", "hist_1d_verex_z_ptd", 5000, -150, 150);
  hist_2d_vertex_positions_ptd = new TH2D("hist_2d_vertex_positions_ptd", "hist_2d_vertex_positions_ptd", 3000, -300, 300, 1500, -150, 150);
  plasma_prop_time = new TH1D("plasma_prop_time", "plasma_prop_time", 100, -50, 50);
  plasma_prop_time_vs_z = new TH2D("plasma_prop_time_vs_z", "Plasma Propagation Time vs Z", 1000, -200, 200, 100, 50000, 100000);
  z_hits_1track_ptd_hist = new TH1D("z_hits_1track_ptd_hist", "z_hits_1track_ptd_hist", 5000, -200, 200);
  z_hits_1track_low_angle_ptd_hist = new TH1D("z_hits_1track_low_angle_ptd_hist", "z_hits_1track_low_angle_ptd_hist", 500, -200, 200);
  z_hits_1track_ptd_hist_energy_cut = new TH1D("z_hits_1track_ptd_hist_energy_cut", "z_hits_1track_ptd_hist_energy_cut", 500, 0, 5);
  z_rec_z_track = new TH1D("z_rec_z_track", "z_rec_z_track", 1000, -25, 25);
  z_z_corrected = new TH1D("z_z_corrected", "z_z_corrected", 1000, -20, 20);
  z_rec_z_track_corrected = new TH1D("z_rec_z_track_corrected", "z_rec_z_track_corrected", 1000, -25, 25);
  angle_vs_plasma_prop_time = new TH2D("angle_vs_plasma_prop_time", "angle_vs_plasma_prop_time", 100, 0, 4, 100, 50000, 100000);
  plasma_prop_time_vs_angle = new TH2D("plasma_prop_time_vs_angle", "plasma_prop_time_vs_angle", 500, 0, 4, 500, 40000, 100000);

  //Initialise Individual Cell Hists
  initialise_cell_histograms(z_hits_1track_low_angle_ptd_hist_per_cell,"z_hits_1track_low_angle_ptd_hist",5000, -150, 150);
  initialise_cell_histograms(plasma_prop_times_per_cell,"plasma_prop_times",500, 0, 90000);
  initialise_cell_histograms(plasma_prop_times_vs_last_hit_time_per_cell,"plasma_prop_times_vs_last_hit_time",1000, 0, 500000,100,40000,90000);
  initialise_cell_histograms(angle_vs_plasma_prop_time_cell,"angle_vs_plasma_prop_time_cell",1, 0, 10000,1,40000,80000);//change bounds!!!

  initialise_cell_histograms(plasma_prop_angle_vary_per_cell,"plasma_prop_angle_vary_per_cell",1,40000,100000);
  initialise_cell_histograms(plasma_prop_drifttime_vary_per_cell,"plasma_prop_drifttime_vary_per_cell",1,40000,100000);
  initialise_cell_histograms(plasma_prop_deadtime_vary_per_cell,"plasma_prop_deadtime_vary_per_cell",1,40000,100000);
  initialise_cell_histograms(plasma_prop_height_vary_per_cell,"plasma_prop_height_vary_per_cell",1,40000,100000);
  initialise_cell_histograms(plasma_prop_all_cut_per_cell,"plasma_prop_all_cut_per_cell",1,40000,100000);

  initialise_cell_histograms(drift_time_vs_height_per_cell,"drift_time_vs_height_per_cell",5000,-150,150,50,-2100,10000);
  initialise_cell_histograms(plasma_prop_vs_drift_per_cell,"plasma_prop_vs_drift_per_cell",100,30000,100000,100,-2100,10000);
  initialise_cell_histograms(plasma_prop_time_neighbour_cells,"plasma_prop_time_neighbour_cells",4,0,4,100,40000,90000);

  initialise_cell_histograms(t5_t6_hist_vec,"t5_t6_hist_vec",200, 0, 90000,200,0,90000);
  initialise_cell_histograms(t5_t6_hist_1d_vec,"t5_t6_hist_1d_vec",200, 30000, 90000);

  plasma_prop_times_per_cell_90 = new TH1D("plasma_prop_times_per_cell_90", "plasma_prop_times_per_cell_90", 1000, 40000,100000);
  plasma_prop_all_cut_per_cell_90 = new TH1D("plasma_prop_all_cut_per_cell_90", "plasma_prop_all_cut_per_cell_90", 1000, 40000,100000);
  plasma_prop_angle_vary_per_cell_90 = new TH1D("plasma_prop_angle_vary_per_cell_90", "plasma_prop_angle_vary_per_cell_90", 1000, 40000,100000);
  plasma_prop_drifttime_vary_per_cell_90 = new TH1D("plasma_prop_drifttime_vary_per_cell_90", "plasma_prop_drifttime_vary_per_cell_90", 1000, 40000,100000);
  plasma_prop_deadtime_vary_per_cell_90 = new TH1D("plasma_prop_deadtime_vary_per_cell_90", "plasma_prop_deadtime_vary_per_cell_90", 1000, 40000,100000);
  plasma_prop_height_vary_per_cell_90 = new TH1D("plasma_prop_height_vary_per_cell_90", "plasma_prop_height_vary_per_cell_90", 1000, 40000,100000);

  plasma_prop_vs_angle_cell_90 = new TH2D("plasma_prop_vs_angle_cell_90", "plasma_prop_vs_angle_cell_90", 1000, 40000,100000, 1000 , 0,3.5);
  plasma_prop_vs_height_cell_90 = new TH2D("plasma_prop_vs_height_cell_90", "plasma_prop_vs_height_cell_90", 1000, 40000,100000 ,1000, -1500, 1500);
  plasma_prop_vs_drift_cell_90 = new TH2D("plasma_prop_vs_drift_cell_90", "plasma_prop_vs_drift_cell_90", 1000, 40000,100000 , 1000 , -2100,10000);
  plasma_prop_vs_dead_cell_90 = new TH2D("plasma_prop_vs_dead_cell_90", "plasma_prop_vs_dead_cell_90", 1000, 40000,100000 , 1000 , 0, 10);
  
}


falaise_skeleton_module_ptd::~falaise_skeleton_module_ptd()
{
  std::cout<<"saving histograms"<<std::endl;
  log_file << "Total lost CD hits: " <<counter_lost_cd<< endl;
  log_file << "Total lost CD hits (with top bot anode ts): " <<counter_lost_cd_all_ts<< endl;
  log_file << "Total lost CD hits (with top ts and anode ts): " <<counter_lost_cd_top_ts<< endl;
  log_file << "Total lost CD hits (with bot ts and anode ts): " <<counter_lost_cd_bot_ts<< endl;
  log_file << "Total lost CD hits (with top ts and bot ts): " <<counter_lost_cd_top_bot_ts<< endl;
  log_file.close();

  save_file->cd();

  t5_vs_height->Write();
  t6_vs_height->Write();
  t5_source_hist->Write();
  t6_source_hist->Write();

  plasma_prop_times_per_cell_90->Write();
  plasma_prop_all_cut_per_cell_90->Write();
  plasma_prop_angle_vary_per_cell_90->Write();
  plasma_prop_drifttime_vary_per_cell_90->Write();
  plasma_prop_deadtime_vary_per_cell_90->Write();
  plasma_prop_height_vary_per_cell_90->Write();

  plasma_prop_vs_angle_cell_90->Write();
  plasma_prop_vs_height_cell_90->Write();
  plasma_prop_vs_drift_cell_90->Write();
  plasma_prop_vs_dead_cell_90->Write();

  //CD
  calo_energy_all_cd->Write();
  z_hits_cd_hist->Write();
  //PTD
  calo_energy_1track_ptd->Write();
  hist_1d_verex_z_ptd->Write();
  hist_2d_vertex_positions_ptd->Write();
  z_hits_1track_ptd_hist->Write();
  z_hits_1track_low_angle_ptd_hist->Write();
  z_hits_1track_ptd_hist_energy_cut->Write();
  z_rec_z_track->Write();
  z_z_corrected->Write();
  z_rec_z_track_corrected->Write();
  plasma_prop_time->Write();
  plasma_prop_time_vs_z->Write();
  angle_vs_plasma_prop_time->Write();
  plasma_prop_time_vs_angle->Write();

   for (auto hist : plasma_prop_time_neighbour_cells) {
        hist->Write(); // Write each histogram to the file
  }

  for (auto hist : plasma_prop_vs_drift_per_cell) {
        hist->Write(); // Write each histogram to the file
  }

  for (auto hist : drift_time_vs_height_per_cell) {
        hist->Write(); // Write each histogram to the file
  }

  for (auto hist : z_hits_1track_low_angle_ptd_hist_per_cell) {
        hist->Write(); // Write each histogram to the file
  }

    for (auto hist : t5_t6_hist_vec) {
        hist->Write(); // Write each histogram to the file
  }

  for (auto hist : t5_t6_hist_1d_vec) {
        hist->Write(); // Write each histogram to the file
  }

  for (auto hist : angle_vs_plasma_prop_time_cell) {
        hist->Write(); // Write each histogram to the file
  }

  for (auto hist : plasma_prop_times_per_cell) {
        hist->Write(); // Write each histogram to the file
  }

  for (auto hist : plasma_prop_times_vs_last_hit_time_per_cell) {
        hist->Write(); // Write each histogram to the file
  }



///PLASMA PROP INDIVIDUAL CELL PLOTS
  // for (auto hist : plasma_prop_drifttime_vary_per_cell) {
  //       hist->Write(); // Write each histogram to the file
  // }

  // for (auto hist : plasma_prop_height_vary_per_cell) {
  //       hist->Write(); // Write each histogram to the file
  // }

  // for (auto hist : plasma_prop_deadtime_vary_per_cell) {
  //       hist->Write(); // Write each histogram to the file
  // }

  // for (auto hist : plasma_prop_angle_vary_per_cell) {
  //       hist->Write(); // Write each histogram to the file
  // }

  // for (auto hist : plasma_prop_all_cut_per_cell) {
  //       hist->Write(); // Write each histogram to the file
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
    udd_tracker_details = module_properties.fetch_boolean("tracker_details");
  else udd_tracker_details = false;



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
    // Ensure the vectors have at least two elements

    // Check if any of the required positions are -1
    if (vertex_posx_vec.at(0) == -1 || vertex_posx_vec.at(1) == -1 ||
        vertex_posy_vec.at(0) == -1 || vertex_posy_vec.at(1) == -1 ||
        vertex_posz_vec.at(0) == -1 || vertex_posz_vec.at(1) == -1) {
      
        return false;
    }

    return true;
}




dpp::chain_module::process_status falaise_skeleton_module_ptd::process(datatools::things & event) {


//////////////////////////////////////
////FIND TIME OF THE EVENT////////////
//////////////////////////////////////

const auto & eh = event.get<snemo::datamodel::event_header>("EH");
const auto & timestamp = eh.get_timestamp();
int64_t ts_seconds = timestamp.get_seconds();
int64_t ts_ps = timestamp.get_picoseconds();

//std::cout<<"Event number: "<<event_number<<std::endl;

if (event_number==0){

std::cout << "Timestamp: " << ts_seconds << " seconds and " << ts_ps << " picoseconds." << std::endl;

start_time_seconds = ts_seconds;
start_time_ps = ts_ps;
const int run_number = eh.get_id().get_run_number();
std::cout<<"Run number: "<<run_number<<std::endl;
std::cout<<"Start time: "<<start_time_seconds<<std::endl;
std::cout<<"Start time ps: "<<ts_ps<<std::endl;
}

const int64_t one_trillion = 1000000000000;
int64_t current_seconds = ts_seconds - start_time_seconds;
int64_t current_ps = ts_ps - start_time_ps;
int64_t current_time = (current_seconds * one_trillion + current_ps);
double_t current_time_us = current_time*pow(10,-6); // Convert to milliseconds
//std::cout<<"Event start time: "<<current_time_us<<std::endl;


if (!event.has("PTD")) {
  log_file << "No PTD bank found in event " << event_number << endl;
  event_number++;
  return dpp::base_module::PROCESS_SUCCESS;
}

  //log_file << "Processing event: " << event_number << endl;

////////////////////////////////////  
////////////////////////////////////
////////////////////////////////////OPEN PTD BANK AND STORE INFO ABOUT CALO AND TRACKER HITS IN HIT ID
////////////////////////////////////
////////////////////////////////////
  const snemo::datamodel::particle_track_data & PTD = event.get<snemo::datamodel::particle_track_data>("PTD");
  const snemo::datamodel::calibrated_data & CD = event.get<snemo::datamodel::calibrated_data>("CD");
  const snemo::datamodel::precalibrated_data & pCD = event.get<snemo::datamodel::precalibrated_data>("pCD");
  const snemo::datamodel::unified_digitized_data & UDD = event.get<snemo::datamodel::unified_digitized_data>("UDD");


  std::vector<double> energy_vec;
  std::vector<double> time_vec;
  vector<int>  particle_type;
  vector<double> track_length_vec;
  vector<double> vertex_posx_vec;
  vector<double> vertex_posy_vec;
  vector<double> vertex_posz_vec;
  vector<geomtools::vector_3d> first_direction_vec;
  

  vector<double> hit_vec;

  vector<int> tracker_IDs_UDD;

  vector<int> tracker_IDs_CD;
  double_t anode_times_for_this_event[2034]={0};
  vector<int> tracker_IDs_ptd;




//////////////////////////////////////////////////////////////////
////////////////////////UDD VARIABLES/////////////////////////////
//////////////////////////////////////////////////////////////////

// Skip processing if UDD bank is not present
if (!event.has("UDD"))
  {
    //std::cout << "No UDD bank found in event " << event_number << std::endl;
    return dpp::base_module::PROCESS_SUCCESS;
  }
const auto & udd_tracker_hits = UDD.get_tracker_hits();
//std::cout<<"Number of UDD tracker hits: "<<udd_tracker_hits.size()<<std::endl;





//////////////////////////////////////////////////////////////////
/////////////////GET CD and pCD VARIABLES/////////////////////////
/////////////////////////////////////////////////////////////////

//////VERT POS FROM CD//////
for (const auto & tracker_hit_cd : CD.tracker_hits()){
  ///get pCD bank
  if ( tracker_hit_cd->get_auxiliaries().has_key("pCD.parent") ) {
  const int pCD_index = tracker_hit_cd->get_auxiliaries().fetch_integer("pCD.parent");
  ///GET TRACKER HIT
  const auto & pcd_tracker_hit = pCD.tracker_hits().at(pCD_index);
  const geomtools::geom_id & tracker_id_cd_ = pcd_tracker_hit->get_geom_id();
  int tracker_id_cd = snemo::datamodel::gg_num(tracker_id_cd_);
  tracker_IDs_CD.push_back(tracker_id_cd);
  //GET TIME FROM LAST HIT ON SAME TRACKER CELL
  double cd_anode_time = tracker_hit_cd->get_anode_time(); //convert to ps
  anode_times_for_this_event[tracker_id_cd]=cd_anode_time;

  //check tracker hit has bot cathode timestamp
  if (pcd_tracker_hit->has_bottom_cathode_drift_time()){
  double z_hit_cd = tracker_hit_cd->get_z() / CLHEP::cm;
  //Fill hist with Z value
  z_hits_cd_hist->Fill(z_hit_cd);
}}}






//////////////////////////////////////////////////////////////////
/////////////////GET PTD VARIABLES/////////////////////////
/////////////////////////////////////////////////////////////////
//std::cout<<"Number of PTD particles: "<<PTD.particles().size()<<std::endl;
for (const datatools::handle<snemo::datamodel::particle_track> & particle : PTD.particles()) {
  //check if only have one track in the event
  if (PTD.particles().size()>0){
  //get calo hits
  const auto& calorimeter_hits = particle->get_associated_calorimeter_hits();
  //get line shape
  const snemo::datamodel::tracker_trajectory &trajectory = particle->get_trajectory();
  //length of track
  const auto& track_length = trajectory.get_pattern().get_shape().get_length();
  ///get track info
  geomtools::vector_3d first_direction = trajectory.get_pattern().get_first();
  geomtools::vector_3d last_direction = trajectory.get_pattern().get_last_direction();
  geomtools::vector_3d last_point = trajectory.get_pattern().get_last();
  const auto &particle_vertices = particle->get_vertices();
  double source_x=-1;
  double source_y=-1;
  double source_z=-1;
  double angle = calculate_angle_to_z_axis(first_direction.x(),first_direction.y(),first_direction.z(),last_point.x(),last_point.y(),last_point.z());
  vector<double> calo_times={};
  //CALO INFO FROM PTD
  for (const auto & calo_hit : calorimeter_hits){
  const double calo_energy_PTD = calo_hit->get_energy() / CLHEP::MeV; 
  calo_energy_1track_ptd->Fill(calo_energy_PTD);
  double calo_time = calo_hit->get_time();
  //std::cout<<"Calo time from PTD: "<<calo_time<<std::endl;
  calo_times.push_back(calo_time);
  }
  //std::cout<<"Number of calo hits associated to track: "<<calorimeter_hits.size()<<std::endl;


  ///GENERAL TRACK INFO EXTRACT
    for (datatools::handle<snemo::datamodel::vertex> iVertex : particle_vertices) {
      snemo::datamodel::vertex vtx = iVertex.get();

      if (vtx.is_on_source_foil()) {
        source_x =  vtx.get_spot().get_position().x()*0.1;
        source_y =  vtx.get_spot().get_position().y()*0.1;
        source_z =  vtx.get_spot().get_position().z()*0.1;
          //plot vertex positions
        hist_2d_vertex_positions_ptd->Fill(source_y,source_z);
        hist_1d_verex_z_ptd->Fill(source_z);
}

}

  /////////////////////////////////////////////////////////
  /////////////GET TRACKER INFO FROM PTD/////////////
  /////////////////////////////////////////////////////////
  //std::cout<<"Number of PTD tracker hits: "<<trajectory.get_cluster().hits().size()<<std::endl;
  const auto& tracker_hits_ptd = trajectory.get_cluster().hits();
  for (const auto & tracker_hit_ptd : tracker_hits_ptd) {
  //use pCD bank to get hit parameters
  if ( tracker_hit_ptd->get_auxiliaries().has_key("pCD.parent") ) {
    const int pCD_index = tracker_hit_ptd->get_auxiliaries().fetch_integer("pCD.parent");
    //get tracker hit
    const auto & pcd_tracker_hit = pCD.tracker_hits().at(pCD_index);
    //if tracker hit has bottom cathode timestamp
    if (pcd_tracker_hit->has_bottom_cathode_drift_time() && pcd_tracker_hit->has_top_cathode_drift_time()){
      //get z pos of hit
      double z_hit_ptd = tracker_hit_ptd->get_z() / CLHEP::cm;
      z_hits_1track_ptd_hist->Fill(z_hit_ptd);

      int tracker_id = tracker_hit_ptd->get_side()*9*113+tracker_hit_ptd->get_row()*9+tracker_hit_ptd->get_layer();
      tracker_IDs_ptd.push_back(tracker_id);

      //get TS values
      double bot_ts = pcd_tracker_hit->get_bottom_cathode_drift_time();
      double top_ts = pcd_tracker_hit->get_top_cathode_drift_time();
      double anode_ts = tracker_hit_ptd->get_anode_time();

      double time_of_anode_ts_from_run_start = anode_ts+current_time_us;
      double drift_time=-2000;
      if (calo_times.size()==1) {
        drift_time = anode_ts-calo_times.at(0);
      }
      //double drift_time = tracker_hit_ptd->get_delayed_time();  - not FILLED for some reason
      //calculate time since last hit in the cell
      double_t time_since_last_hit = (time_of_anode_ts_from_run_start-time_last_hit[tracker_id]);
      // std::cout<<"Tracker ID: "<<tracker_id<<std::endl;
      // std::cout<<"current time: "<<current_time_us<<std::endl;
      // std::cout<<"Anode ts: "<<anode_ts<<std::endl;
      // std::cout<<"Time since last hit: "<<time_since_last_hit<<std::endl;
      int direct_cells_active=0;
      int corner_cells_active=0;
    
      calc_number_cells_active_in_same_event(tracker_id,time_last_hit,time_of_anode_ts_from_run_start,anode_ts,anode_times_for_this_event,direct_cells_active,corner_cells_active);
          
          
      //cout<<"Number of directly adjacent cells active in UDD: "<<direct_cells_active<<endl;

      time_last_hit[tracker_id] = time_of_anode_ts_from_run_start;
      z_last_hit[tracker_id] = z_hit_ptd;

      //manually calculate z value from timestamps
      double z_man = 2.945*100*0.5*(bot_ts-top_ts)*pow((top_ts+bot_ts),-1);
      double z_rel = 0.5*(bot_ts-top_ts)*pow((top_ts+bot_ts),-1);
      //have set assumption of the height here - assumption that needs to be tested!
      //calculate corrected z using k
      double z_corrected_term = (bot_ts-top_ts)*pow((top_ts+bot_ts),-1);
      double leff = 2.945*100;
      double k = 0.015*0.01;
      double z_corrected = leff*0.5*z_corrected_term - k*pow(leff,2)*0.25*z_corrected_term*(1-abs(z_corrected_term));
      //find corresponding value of z to track passing through the cell
      double z_track = calculate_z(tracker_hit_ptd->get_x(),tracker_hit_ptd->get_y(),first_direction.x(),first_direction.y(),first_direction.z(),last_point.x(),last_point.y(),last_point.z());

      /////////////////////////////////////////////
      /////////////ANALYSE TRACKER HIT/////////////
      /////////////////////////////////////////////

      //UNSELECTED GENERAL HISTS
     // std::cout<<"Filling general hists"<<std::endl;
      z_rec_z_track->Fill(z_hit_ptd-z_track);
      plasma_prop_time->Fill((bot_ts+top_ts));
      plasma_prop_time_vs_z->Fill(z_hit_ptd,(bot_ts+top_ts));
      z_z_corrected->Fill(z_hit_ptd-z_corrected);
      z_rec_z_track_corrected->Fill(z_corrected-z_track);
      angle_vs_plasma_prop_time->Fill(angle,bot_ts+top_ts);
      plasma_prop_time_vs_angle->Fill(angle,bot_ts+top_ts);


      if (tracker_id==72){
      t5_vs_height->Fill(z_rel,bot_ts);
      t6_vs_height->Fill(z_rel,top_ts);
      t5_source_hist->Fill(bot_ts);
      t5_source_hist->Fill(top_ts);}

      //UNSELECTED PER CELL HISTS
     // std::cout<<"Filling per cell hists"<<std::endl;
      if (tracker_id<2034){
      plasma_prop_times_per_cell[(tracker_id)]->Fill((bot_ts+top_ts));
      //std::cout<<"Filling time since last hit hist for cell "<<tracker_id<<" with time since last hit "<<time_since_last_hit<<" and plasma prop time "<<bot_ts+top_ts<<std::endl;
  
      angle_vs_plasma_prop_time_cell[(tracker_id)]->Fill(angle,bot_ts+top_ts);}

      //ANGLE SELECTION
      if (angle<1.6580 && angle>1.4835){//10 degree range from 85 to 95 degrees to the normal 
      //  std::cout<<"drift time "<<drift_time<<std::endl;
          z_hits_1track_low_angle_ptd_hist->Fill(z_hit_ptd);
        if (tracker_id<2034){z_hits_1track_low_angle_ptd_hist_per_cell[(tracker_id)]->Fill(z_hit_ptd);}
        drift_time_vs_height_per_cell[tracker_id]->Fill(z_hit_ptd,drift_time,1);
        plasma_prop_vs_drift_per_cell[tracker_id]->Fill(bot_ts+top_ts,drift_time,1);
        plasma_prop_time_neighbour_cells[tracker_id]->Fill(direct_cells_active,bot_ts+top_ts);

        if (time_since_last_hit>0 && direct_cells_active==0){
      plasma_prop_times_vs_last_hit_time_per_cell[(tracker_id)]->Fill(time_since_last_hit,bot_ts+top_ts);}
      }

      //variable_bounds
      double angle_bounds[2]={1.48352,1.658062};//10 deg range
      double drift_time_bounds[2]={-100,1000};
      double dead_time_bounds[2]={0.02,2000};
      double height_bounds[2]={-1500,-1250};
      
      //  std::cout<<"Filling variation hists"<<std::endl;
      //ANGLE VARIATION
  int check_tracker_id = 63;
      if (tracker_id==check_tracker_id){
      plasma_prop_times_per_cell_90->Fill((bot_ts+top_ts));}

      if (check_bounds(z_hit_ptd, height_bounds) && check_bounds(drift_time, drift_time_bounds)){
      plasma_prop_angle_vary_per_cell[(tracker_id)]->Fill((bot_ts+top_ts));
      if (tracker_id==check_tracker_id){
      plasma_prop_angle_vary_per_cell_90->Fill((bot_ts+top_ts));
      plasma_prop_vs_angle_cell_90->Fill((bot_ts+top_ts),angle);
      }
      }

      //TIME SINCE LAST HIT VARIATION
      if (check_bounds(angle,angle_bounds),check_bounds(z_hit_ptd, height_bounds), check_bounds(drift_time, drift_time_bounds)){
      plasma_prop_deadtime_vary_per_cell[(tracker_id)]->Fill((bot_ts+top_ts));
      if (tracker_id==check_tracker_id){
      plasma_prop_deadtime_vary_per_cell_90->Fill((bot_ts+top_ts));
      plasma_prop_vs_dead_cell_90->Fill((bot_ts+top_ts),time_since_last_hit);
      }      
      }

      //Z VARIATION
      if (check_bounds(drift_time, drift_time_bounds)  && check_bounds(angle, angle_bounds)){
      plasma_prop_height_vary_per_cell[(tracker_id)]->Fill((bot_ts+top_ts));
      if (tracker_id==check_tracker_id){
      plasma_prop_height_vary_per_cell_90->Fill((bot_ts+top_ts));
      plasma_prop_vs_height_cell_90->Fill((bot_ts+top_ts),z_hit_ptd);
      }
      }

      //DRIFT TIME VARIATION
      if (check_bounds(z_hit_ptd, height_bounds)  && check_bounds(angle,angle_bounds)){
      plasma_prop_drifttime_vary_per_cell[(tracker_id)]->Fill((bot_ts+top_ts));
      if (tracker_id==check_tracker_id){
      plasma_prop_drifttime_vary_per_cell_90->Fill((bot_ts+top_ts));
      plasma_prop_vs_drift_cell_90->Fill((bot_ts+top_ts),drift_time);
      }
      }

      //DRIFT TIME VARIATION
      if (check_bounds(z_hit_ptd, height_bounds)  && check_bounds(drift_time, drift_time_bounds)  && check_bounds(angle, angle_bounds)){
      plasma_prop_all_cut_per_cell[(tracker_id)]->Fill((bot_ts+top_ts));
      if (tracker_id==check_tracker_id){
      plasma_prop_all_cut_per_cell_90->Fill((bot_ts+top_ts));
      }
      }

  }}}}}


//////////////////////////////////////////////////////////////////////////////////////
////////////SUM OVER CD TO LOOK FOR EXTRA 'MISSED' ACTIVATED TRACKER CELLS////////////
//////////////////////////////////////////////////////////////////////////////////////

    std::vector<int> not_in_ptd;

    // Check each number in tracker_IDs_CD
    for (int id_UDD : tracker_IDs_UDD) {
        if (std::find(tracker_IDs_ptd.begin(), tracker_IDs_ptd.end(), id_UDD) == tracker_IDs_ptd.end() && cells_next_to_each_other(id_UDD,tracker_IDs_ptd)==true) {
            not_in_ptd.push_back(id_UDD); // Add to the result if not found in PTD
        }
    }

//std::cout<<"Number of UDD tracker hits not in PTD: "<<not_in_ptd.size()<<std::endl;
 for (const auto & udd_tracker_hit : udd_tracker_hits)
	{
	  const geomtools::geom_id & udd_tracker_geom_id = udd_tracker_hit->get_geom_id();
    int tracker_id_UDD = snemo::datamodel::gg_num(udd_tracker_geom_id);

	  const auto & udd_tracker_front_times = udd_tracker_hit->get_times().front();

	  double udd_tracker_anode_time = -1;
	  double udd_tracker_bottom_cathode_time = -1;
	  double udd_tracker_top_cathode_time = -1;

  const uint16_t R0 = snemo::datamodel::tracker_digitized_hit::ANODE_R0;
  const uint16_t R1 = snemo::datamodel::tracker_digitized_hit::ANODE_R1;
  const uint16_t R2 = snemo::datamodel::tracker_digitized_hit::ANODE_R2;
  const uint16_t R3 = snemo::datamodel::tracker_digitized_hit::ANODE_R3;
  const uint16_t R4 = snemo::datamodel::tracker_digitized_hit::ANODE_R4;

  double_t t0_udd = -100;
  double_t t1_udd = -100;
  double_t t2_udd = -100;
  double_t t3_udd = -100;
  double_t t4_udd = -100;
  double_t t5_udd = -100;
  double_t t6_udd = -100;



  if (udd_tracker_front_times.has_anode_time(R0)){
    t0_udd = udd_tracker_front_times.get_anode_time(R0) * TRACKER_TDC2nSEC;
}

  if (udd_tracker_front_times.has_anode_time(R1)){
    t1_udd = udd_tracker_front_times.get_anode_time(R1) * TRACKER_TDC2nSEC;
}

  if (udd_tracker_front_times.has_anode_time(R2)){
    t2_udd = udd_tracker_front_times.get_anode_time(R2) * TRACKER_TDC2nSEC;
}

  if (udd_tracker_front_times.has_anode_time(R3)){
    t3_udd = udd_tracker_front_times.get_anode_time(R3) * TRACKER_TDC2nSEC;
}

  if (udd_tracker_front_times.has_anode_time(R4)){
    t4_udd = udd_tracker_front_times.get_anode_time(R4) * TRACKER_TDC2nSEC;
}

  if (udd_tracker_front_times.has_bottom_cathode_time()){
    t5_udd = udd_tracker_front_times.get_bottom_cathode_time() * TRACKER_TDC2nSEC;
}

  if (udd_tracker_front_times.has_top_cathode_time()){
    t6_udd = udd_tracker_front_times.get_top_cathode_time() * TRACKER_TDC2nSEC;
}


   t5_t6_hist_vec[tracker_id_UDD]->Fill((t6_udd-t0_udd),(t5_udd-t0_udd),1);

   t5_t6_hist_1d_vec[tracker_id_UDD]->Fill((t6_udd-t0_udd),1);
   t5_t6_hist_1d_vec[tracker_id_UDD]->Fill((t5_udd-t0_udd),1);

    if (std::find(not_in_ptd.begin(), not_in_ptd.end(), tracker_id_UDD) == not_in_ptd.end()){
  counter_lost_cd+=1;
  if (udd_tracker_front_times.has_bottom_cathode_time() && udd_tracker_front_times.has_top_cathode_time() && udd_tracker_front_times.has_anode_time(R0)){
  counter_lost_cd_all_ts+=1;
      }
  else if (udd_tracker_front_times.has_bottom_cathode_time() && udd_tracker_front_times.has_anode_time(R0)){
  counter_lost_cd_top_ts+=1;
      }
  else if (udd_tracker_front_times.has_top_cathode_time() && udd_tracker_front_times.has_anode_time(R0)){
  counter_lost_cd_bot_ts+=1;
      }
  else if (udd_tracker_front_times.has_top_cathode_time() && udd_tracker_front_times.has_bottom_cathode_time()){
  counter_lost_cd_top_bot_ts+=1;
      }
	}}





//////////////////////////////////////////////////////////////////
/////////////////GET CD and pCD VARIABLES/////////////////////////
/////////////////////////////////////////////////////////////////

//////ENERGY FROM CD//////  
for (const auto & calo_hit : CD.calorimeter_hits()){
  ///ENERGY OF ASSOC CALO HIT TO TRACK
  const double calo_energy_CD = calo_hit->get_energy() / CLHEP::MeV; 
  ///Fill Hist
  calo_energy_all_cd->Fill(calo_energy_CD);
}

//////VERT POS FROM CD//////
for (const auto & tracker_hit_cd : CD.tracker_hits()){
  ///get pCD bank
  if ( tracker_hit_cd->get_auxiliaries().has_key("pCD.parent") ) {
  const int pCD_index = tracker_hit_cd->get_auxiliaries().fetch_integer("pCD.parent");
  ///GET TRACKER HIT
  const auto & pcd_tracker_hit = pCD.tracker_hits().at(pCD_index);
  const geomtools::geom_id & tracker_id_cd_ = pcd_tracker_hit->get_geom_id();
  int tracker_id_cd = snemo::datamodel::gg_num(tracker_id_cd_);

  //GET TIME FROM LAST HIT ON SAME TRACKER CELL
  double cd_anode_time = tracker_hit_cd->get_anode_time(); //convert to ps
  //const auto gg_time_values = udd_tracker_hit->get_times();
  double_t time_last_hit_cd = cd_anode_time+current_time_us;

  time_last_hit[tracker_id_cd] = time_last_hit_cd;

  //check tracker hit has bot cathode timestamp
  if (pcd_tracker_hit->has_bottom_cathode_drift_time()){
  double z_hit_cd = tracker_hit_cd->get_z() / CLHEP::cm;
  //Fill hist with Z value
  z_hits_cd_hist->Fill(z_hit_cd);
}}}








//////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////

  event_number++;
  return dpp::base_module::PROCESS_SUCCESS;
}

// Implement check_omnums, are_vertex_positions_valid, and sort_vectors_by_time...









//const snemo::datamodel::tracker_trajectory &trajectory = track.get_trajectory();

    //            ptdparticle->set_track_length(trajectory.get_pattern().get_shape().get_length()





