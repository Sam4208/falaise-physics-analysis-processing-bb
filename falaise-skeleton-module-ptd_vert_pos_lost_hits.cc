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
#include <iostream>
#include <fstream>
#include <string>

#include "CLHEP/Units/SystemOfUnits.h"

const double CALO_ADC2MV = 2500./4096; // in mV/tick
const double CALO_SAMPLING_PERIOD_NS = 0.390625; // in ns
const double CALO_TDC2SEC = 6.25E-9; // in seconds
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

  ifstream plasma_prop_times_file;
  ifstream plasma_prop_times_file_single;
  double plasma_prop_times[2034];
  double plasma_prop_times_single[2034];

  double t5t6_count[2034];

  double t5t6_count_noppt[2034];
  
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

  TH1D* calo_energy_1track_ptd;
  TH1D* z_rec_z_track;
  TH1D* plasma_prop_time;
  TH2D* plasma_prop_time_vs_z;
  TH1D* z_z_corrected;
  TH1D* z_rec_z_track_corrected;

  TH2D* hist_of_cell_positions_seen_hits;
  TH2D* hist_of_cell_positions_hidden_hits;

  TH2D* error_vs_height_2d;
  TH2D* error_vs_height_2d_72;
  TH2D* error_vs_height_2d_chi2;
  TH1D* error_chi2;
  TH2D* error_vs_drift;
  TH2D* error_vs_angle;
  TH2D* error_vs_height_2d_full_cut;
  TH2D* error_vs_drift_2d_full_cut;
  TH2D* error_vs_angle_2d_full_cut;

  TH2D* drift_vs_angle;
  TH2D* drift_vs_height;
  TH2D* error_vs_energy;

  TH2D* xy_closest_approach_in_cell_seen_hits;
  TH2D* xy_closest_approach_in_cell_hidden_hits;


  TH2D* xy_closest_approach_in_cell_hidden_hits_t5_t6;
  TH2D* z_closest_approach_in_cell_hidden_hits_t5_t6;
  TH2D* xy_track_in_cell_hidden_hits_t5_t6;
  TH2D* xy_track_in_cell_hidden_hits_72;

  TH1D* hist_seen_hits_cell_numbers_count;
  TH1D* hist_hidden_hits_cell_numbers_count;

  TH1D* error_ptd_top_ts_only;
  TH1D* error_ptd_bot_ts_only;

  TH1D* r_all_cells_seen_hits;
  TH1D* r_from_nearest_track_calc_all_cells_seen_hits;

  TH2D* xy_track_in_cell_seen_hits;
  TH2D* xy_track_in_cell_seen_hits_72;
  TH2D* xy_track_full_in_cell_seen_hits;
  TH2D* xy_tracker_full_seen_hits;
  TH2D* xy_track_in_cell_hidden_hits;

  TH1D* z_closest_approach_in_cell_seen_hits;
  TH1D* z_closest_approach_in_cell_hidden_hits;

  TH1D* z_difference_in_cell_seen_hits;
  TH1D* z_difference_in_cell_hidden_hits;
  TH1D* z_saved_hits;

  TH1D* z_difference_in_cell_k_seen_hits_full;
  TH1D* z_difference_k_vs_normal;

  TH2D* t5t6_cell_1;

  TH1D* z_difference_in_cell_anode_hits_2_4;
  TH1D* z_difference_in_cell_anode_hits_2_3;
  TH1D* z_difference_in_cell_anode_hits_1_4;
  TH1D* z_difference_in_cell_anode_hits_1_3;
  TH1D* z_saved_hits_anode_hits_2_4;
  TH1D* z_saved_hits_anode_hits_2_3;
  TH1D* z_saved_hits_anode_hits_1_4;
  TH1D* z_saved_hits_anode_hits_1_3;
  TH1D* z_difference_in_cell_hidden_hits_no_ppt_t6;
  TH1D* z_difference_in_cell_hidden_hits_no_ppt_t5;

  TH2D* z_difference_in_cell_hidden_hits_t5_height;
  TH2D* z_difference_in_cell_hidden_hits_t6_height;
  TH2D* z_difference_in_cell_hidden_hits_no_ppt_t5_height;
  TH2D* z_difference_in_cell_hidden_hits_no_ppt_t6_height;

  TH2D* error_vs_height_2d_ptd_bot_ts_only;
  TH2D* error_vs_height_2d_ptd_top_ts_only;

  vector<TH2D*> t5_t6_hist_vec;

  vector<TH1D*> t5_t6_hist_1d_vec;

  vector<TH1D*> z_difference_in_cell_seen_hits_individual;
  vector<TH1D*> z_difference_in_cell_hidden_hits_individual;

  vector<TH1D*> z_difference_in_cell_hidden_hits_no_ppt_individual;

  TH2D* plasma_prop_time_vs_angle;

  int counter_hits;
  int usable_hit;
  int counter_good_hits;
  int counter_hits_gained_simple;
  int counter_hits_gained_no_ppt_simple;
  int counter_t0;
  int counter_t1;
  int counter_t2;
  int counter_t3;
  int counter_t4;
  int counter_t5;
  int counter_t6;

  
  int counter_lost_cd;
  int counter_lost_cd_all_ts;
  int counter_lost_cd_top_ts;
  int counter_lost_cd_bot_ts;
  int counter_lost_cd_top_bot_ts;

  double_t time_last_hit[2034];

  double z_last_hit[2034];

  //Individual Cell Hists

  std::vector<TH1D*> z_hits_1track_low_angle_ptd_hist_per_cell;
  

  
  int counter_tracks_per_event[16] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
  

bool check_bounds(double value, double bounds[2]){

if (value>bounds[0] && value<bounds[1]){
  return true;
} else {
  return false;}
}


bool cells_next_to_each_other(int id_udd,int id_ptd){

 const auto gid_udd = snemo::datamodel::gg_gid(id_udd,true);

 int side_udd = gid_udd.get(1);
 int row_udd = gid_udd.get(2);
 int column_udd = gid_udd.get(3);

 const auto gid_ptd = snemo::datamodel::gg_gid(id_ptd,true);

 int side_ptd = gid_ptd.get(1);
 int row_ptd = gid_ptd.get(2);
 int column_ptd = gid_ptd.get(3);

 if (side_udd==side_ptd){
  if (abs(row_udd-row_ptd)<2 && abs(column_udd-column_ptd)<2){
    return true;
  }}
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


bool is_udd_in_ptd(const vector<int> (&tracker_IDs_PTD)[20], int id_UDD) {

for (int particle=0; particle<20; particle++){

if (std::find(tracker_IDs_PTD[particle].begin(), tracker_IDs_PTD[particle].end(), id_UDD) != tracker_IDs_PTD[particle].end()){
return true;}}

return false;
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


bool does_line_pass_through_box(double x_min, double x_max, double y_min, double y_max,
                                const double vx, const double vy, const double vz,
                                const double x0, const double y0, const double z0) {
    // Check if the direction vector is zero in the XY plane
    if (vx == 0 && vy == 0) {
        // Line is parallel to the Z-axis, check if (x0, y0) is inside the box
        return (x0 >= x_min && x0 <= x_max && y0 >= y_min && y0 <= y_max);
    }

    // Check intersection with the box edges in the XY plane
    // Parametric equations: x = x0 + vx * t, y = y0 + vy * t
    vector<double> t_values;

    // Check intersections with vertical edges (x = x_min and x = x_max)
    if (vx != 0) {
        double t1 = (x_min - x0) / vx;
        double t2 = (x_max - x0) / vx;
        t_values.push_back(t1);
        t_values.push_back(t2);
    }

    // Check intersections with horizontal edges (y = y_min and y = y_max)
    if (vy != 0) {
        double t3 = (y_min - y0) / vy;
        double t4 = (y_max - y0) / vy;
        t_values.push_back(t3);
        t_values.push_back(t4);
    }

    // Check if any of the intersection points lie within the box
    for (double t : t_values) {
        double x = x0 + vx * t;
        double y = y0 + vy * t;

        if (x >= x_min && x <= x_max && y >= y_min && y <= y_max) {
            return true;
        }
    }

    // No intersection found
    return false;
}


vector<double> calc_z_closest_approach(double x_wire, double y_wire, 
                   const double vx, const double vy, const double vz, 
                   const double x0, const double y0, const double z0) {

    // Calculate the direction vector from two points
    // x = x0 + vx * t;
    // y = y0 + vy * t;
    // z = z0 + vz * t;

    double a = vy*pow(vx,-1);
    double b = y0 - (x0*a);

    double x_line_closest_approach = (x_wire+(a*y_wire)-(a*b))*pow(1+pow(a,2),-1);
    double y_line_closest_approach = (x_line_closest_approach*a)+b;
    double z = z0 + ((x_line_closest_approach - x0)*pow(vx,-1))*vz;

    vector<double> pos;
    pos.push_back(x_line_closest_approach);
    pos.push_back(y_line_closest_approach);
    pos.push_back(z);
    pos.push_back(a);
    pos.push_back(b);



    return pos;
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


  int i=0;
  string line;
  while (getline(plasma_prop_times_file, line)) {
      plasma_prop_times[i]=0;
      i+=1;
    }

  for (int j=0;j<2034;j++){
      t5t6_count[j]=0;
      t5t6_count_noppt[j]=0;
  }
  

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

  //PTD BANK PLOTS
  //calo
  calo_energy_1track_ptd = new TH1D("calo_energy_1track_ptd", "calo_energy_1track_ptd", 100, 0, 6);
  //track
  hist_1d_verex_z_ptd = new TH1D("hist_1d_verex_z_ptd", "hist_1d_verex_z_ptd", 1, -200, 200);
  hist_2d_vertex_positions_ptd = new TH2D("hist_2d_vertex_positions_ptd", "hist_2d_vertex_positions_ptd", 1, -300, 300, 1, -200, 200);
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

  t5t6_cell_1 = new TH2D("t5t6_cell_1", "t5t6_cell_1", 200, 0, 200000, 200, 0, 200000);

  hist_of_cell_positions_seen_hits = new TH2D("hist_of_cell_positions_seen_hits", "hist_of_cell_positions_seen_hits", 200, -500, 500, 500, -2500, 2500);
  hist_of_cell_positions_hidden_hits = new TH2D("hist_of_cell_positions_hidden_hits", "hist_of_cell_positions_hidden_hits", 200, -500, 500, 500, -2500, 2500);

  xy_closest_approach_in_cell_seen_hits = new TH2D("xy_closest_approach_in_cell_seen_hits", "xy_closest_approach_in_cell_seen_hits", 100, -50, 50, 100, -50, 50);
  xy_closest_approach_in_cell_hidden_hits = new TH2D("xy_closest_approach_in_cell_hidden_hits", "xy_closest_approach_in_cell_hidden_hits", 100, -50, 50, 100, -50, 50);

  xy_closest_approach_in_cell_hidden_hits_t5_t6 = new TH2D("xy_closest_approach_in_cell_hidden_hits_t5_t6", "xy_closest_approach_in_cell_hidden_hits_t5_t6", 100, -50, 50, 100, -50, 50);
  z_closest_approach_in_cell_hidden_hits_t5_t6 = new TH2D("z_closest_approach_in_cell_hidden_hits_t5_t6", "z_closest_approach_in_cell_hidden_hits_t5_t6", 500, -1500, 1500, 100, -50, 50);
  xy_track_in_cell_hidden_hits_t5_t6 = new TH2D("xy_track_in_cell_hidden_hits_t5_t6", "xy_track_in_cell_hidden_hits_t5_t6", 100, -50, 50, 100, -50, 50);
  xy_track_in_cell_hidden_hits_72 = new TH2D("xy_track_in_cell_hidden_hits_72", "xy_track_in_cell_hidden_hits_72", 100, -50, 50, 100, -50, 50);

  hist_seen_hits_cell_numbers_count = new TH1D("hist_seen_hits_cell_numbers_count", "hist_seen_hits_cell_numbers_count", 2034, 0, 2034);
  hist_hidden_hits_cell_numbers_count = new TH1D("hist_hidden_hits_cell_numbers_count", "hist_hidden_hits_cell_numbers_count", 2034, 0, 2034);


  r_all_cells_seen_hits = new TH1D("r_all_cells_seen_hits", "r_all_cells_seen_hits", 100, 0, 50);
  r_from_nearest_track_calc_all_cells_seen_hits = new TH1D("r_from_nearest_track_calc_all_cells_seen_hits", "r_from_nearest_track_calc_all_cells_seen_hits", 100, 0, 50);

  xy_track_in_cell_seen_hits = new TH2D("xy_track_in_cell_seen_hits", "xy_track_in_cell_seen_hits", 100, -50, 50, 100, -50, 50);
  xy_track_in_cell_seen_hits_72 = new TH2D("xy_track_in_cell_seen_hits_72", "xy_track_in_cell_seen_hits_72", 100, -50, 50, 100, -50, 50);
  xy_track_full_in_cell_seen_hits = new TH2D("xy_track_full_in_cell_seen_hits", "xy_track_full_in_cell_seen_hits", 800, 0, 400, 1200, 1800, 2400);

  xy_tracker_full_seen_hits = new TH2D("xy_tracker_full_seen_hits", "xy_tracker_full_seen_hits", 1200, -600, 600, 5000, -2500, 2500);
  xy_track_in_cell_hidden_hits = new TH2D("xy_track_in_cell_hidden_hits", "xy_track_in_cell_hidden_hits", 100, -50, 50, 100, -50, 50);

  z_closest_approach_in_cell_seen_hits = new TH1D("z_closest_approach_in_cell_seen_hits", "z_closest_approach_in_cell_seen_hits", 500, -1500, 1500);
  z_closest_approach_in_cell_hidden_hits = new TH1D("z_closest_approach_in_cell_hidden_hits", "z_closest_approach_in_cell_hidden_hits", 500, -1500, 1500);


  z_difference_in_cell_k_seen_hits_full = new TH1D("z_difference_in_cell_k_seen_hits_full", "z_difference_in_cell_k_seen_hits_full", 500, -500, 500);
  z_difference_k_vs_normal = new TH1D("z_difference_k_vs_normal", "z_difference_k_vs_normal", 500, -500, 500);
  z_difference_in_cell_seen_hits = new TH1D("z_difference_in_cell_seen_hits", "z_difference_in_cell_seen_hits", 500, -500, 500);
  z_difference_in_cell_hidden_hits = new TH1D("z_difference_in_cell_hidden_hits", "z_difference_in_cell_hidden_hits", 500, -1000, 1000);
  z_saved_hits = new TH1D("z_saved_hits", "z_saved_hits", 5000, -1500, 1500);

  z_difference_in_cell_anode_hits_2_4 = new TH1D("z_difference_in_cell_anode_hits_2_4", "z_difference_in_cell_anode_hits_2_4", 500, -1500, 1500);
  z_difference_in_cell_anode_hits_2_3 = new TH1D("z_difference_in_cell_anode_hits_2_3", "z_difference_in_cell_anode_hits_2_3", 500, -1500, 1500);
  z_difference_in_cell_anode_hits_1_4 = new TH1D("z_difference_in_cell_anode_hits_1_4", "z_difference_in_cell_anode_hits_1_4", 500, -1500, 1500);
  z_difference_in_cell_anode_hits_1_3 = new TH1D("z_difference_in_cell_anode_hits_1_3", "z_difference_in_cell_anode_hits_1_3", 500, -1500, 1500);
  z_saved_hits_anode_hits_2_4 = new TH1D("z_saved_hits_anode_hits_2_4", "z_saved_hits_anode_hits_2_4", 500, -1500, 1500);
  z_saved_hits_anode_hits_2_3 = new TH1D("z_saved_hits_anode_hits_2_3", "z_saved_hits_anode_hits_2_3", 500, -1500, 1500);
  z_saved_hits_anode_hits_1_4 = new TH1D("z_saved_hits_anode_hits_1_4", "z_saved_hits_anode_hits_1_4", 500, -1500, 1500);
  z_saved_hits_anode_hits_1_3 = new TH1D("z_saved_hits_anode_hits_1_3", "z_saved_hits_anode_hits_1_3", 500, -1500, 1500);

  z_difference_in_cell_hidden_hits_no_ppt_t5 = new TH1D("z_difference_in_cell_hidden_hits_no_ppt_t5", "z_difference_in_cell_hidden_hits_no_ppt_t5", 500, -500, 500);
  z_difference_in_cell_hidden_hits_no_ppt_t6 = new TH1D("z_difference_in_cell_hidden_hits_no_ppt_t6", "z_difference_in_cell_hidden_hits_no_ppt_t6", 500, -500, 500);

  z_difference_in_cell_hidden_hits_t5_height = new TH2D("z_difference_in_cell_hidden_hits_t5_height", "z_difference_in_cell_hidden_hits_t5_height", 1000, -200, 200, 20, -1500, 1500);
  z_difference_in_cell_hidden_hits_t6_height = new TH2D("z_difference_in_cell_hidden_hits_t6_height", "z_difference_in_cell_hidden_hits_t6_height", 1000, -200, 200, 20, -1500, 1500);
  z_difference_in_cell_hidden_hits_no_ppt_t5_height = new TH2D("z_difference_in_cell_hidden_hits_no_ppt_t5_height", "z_difference_in_cell_hidden_hits_no_ppt_t5_height", 1000, -200, 200, 20, -1500, 1500);
  z_difference_in_cell_hidden_hits_no_ppt_t6_height = new TH2D("z_difference_in_cell_hidden_hits_no_ppt_t6_height", "z_difference_in_cell_hidden_hits_no_ppt_t6_height", 1000, -200, 200, 20, -1500, 1500);

  error_vs_height_2d = new TH2D("error_vs_height_2d", "error_vs_height_2d", 1000, -200, 200, 20, -1500, 1500);

  error_vs_height_2d_72 = new TH2D("error_vs_height_2d_72", "error_vs_height_2d_72", 1000, -200, 200, 20, -1500, 1500);

  error_vs_height_2d_ptd_bot_ts_only = new TH2D("error_vs_height_2d_ptd_bot_ts_only", "error_vs_height_2d_ptd_bot_ts_only", 1000, -200, 200, 20, -1500, 1500);
  error_vs_height_2d_ptd_top_ts_only = new TH2D("error_vs_height_2d_ptd_top_ts_only", "error_vs_height_2d_ptd_top_ts_only", 1000, -200, 200, 20, -1500, 1500);
  
  error_ptd_top_ts_only  = new TH1D("error_ptd_top_ts_only", "error_ptd_top_ts_only", 1000, -1500, 1500);
  error_ptd_bot_ts_only  = new TH1D("error_ptd_bot_ts_only", "error_ptd_bot_ts_only", 1000, -1500, 1500);

  error_vs_height_2d_chi2 = new TH2D("error_vs_height_2d_chi2", "error_vs_height_2d_chi2", 1000, -20, 20, 20, -1500, 1500);
  error_chi2 = new TH1D("error_chi2", "error_chi2", 1000, -20, 20);

  error_vs_height_2d_full_cut = new TH2D("error_vs_height_2d_full_cut", "error_vs_height_2d_full_cut", 1000,  -200, 200, 20, -1500, 1500);
  error_vs_drift_2d_full_cut = new TH2D("error_vs_drift_2d_full_cut", "error_vs_drift_2d_full_cut", 1000, -200, 200, 20, -2100, 5000);
  error_vs_angle_2d_full_cut = new TH2D("error_vs_angle_2d_full_cut", "error_vs_angle_2d_full_cut", 1000, -200, 200, 20, 0, 3.3);
  error_vs_angle = new TH2D("error_vs_angle", "error_vs_angle", 1000, -200, 200, 20, 0, 3.3);
  error_vs_drift = new TH2D("error_vs_drift", "error_vs_drift", 1000, -200, 200, 20, -2100, 5000);

  drift_vs_angle = new TH2D("drift_vs_angle", "drift_vs_angle", 20, 0, 4, 100, 0, 5000);
  drift_vs_height = new TH2D("drift_vs_height", "drift_vs_height", 200, -1500, 1500, 200, 0, 5000);

  error_vs_energy = new TH2D("error_vs_energy", "error_vs_energy", 1000, -200, 200, 20, 0, 1.5);

  //Initialise Individual Cell Hists
  initialise_cell_histograms(z_hits_1track_low_angle_ptd_hist_per_cell,"z_hits_1track_low_angle_ptd_hist",5000, -150, 150);

  initialise_cell_histograms(t5_t6_hist_vec,"t5_t6_hist_vec",200, 0, 90000,200,0,90000);

  initialise_cell_histograms(t5_t6_hist_1d_vec,"t5_t6_hist_1d_vec",200, 30000, 90000);

  initialise_cell_histograms(z_difference_in_cell_seen_hits_individual,"z_difference_in_cell_seen_hits_individual",500,-500,500);
  initialise_cell_histograms(z_difference_in_cell_hidden_hits_individual,"z_difference_in_cell_hidden_hits_individual",500,-500,500);
  
  counter_hits=0;
  usable_hit=0;
  counter_good_hits=0;
  counter_hits_gained_simple=0;
  counter_hits_gained_no_ppt_simple=0;
  counter_t0=0;
  counter_t1=0;
  counter_t2=0;
  counter_t3=0;
  counter_t4=0;
  counter_t5=0;
  counter_t6=0;


}


falaise_skeleton_module_ptd::~falaise_skeleton_module_ptd()
{
  
  std::cout<<"saving histograms"<<std::endl;
  log_file << "Total lost CD hits: " <<counter_lost_cd<< endl;
  log_file << "Total lost CD hits (with top bot anode ts): " <<counter_lost_cd_all_ts<< endl;
  log_file << "Total lost CD hits (with top ts and anode ts): " <<counter_lost_cd_top_ts<< endl;
  log_file << "Total lost CD hits (with bot ts and anode ts): " <<counter_lost_cd_bot_ts<< endl;
  log_file << "Total lost CD hits (with top ts and bot ts): " <<counter_lost_cd_top_bot_ts<< endl;
  for (int j=0;j<2034;j++){
  log_file << "Cell ID: " <<j<< " T5T6 count: " <<t5t6_count[j]<< endl;
  log_file << "Cell ID: " <<j<< " T5T6 no PPT count: ***** " <<t5t6_count_noppt[j]<< endl;
  }

  log_file.close();

  save_file->cd();

  error_vs_height_2d_ptd_bot_ts_only->Write();
  error_vs_height_2d_ptd_top_ts_only->Write();

  error_ptd_bot_ts_only->Write();
  error_ptd_top_ts_only->Write();

  xy_tracker_full_seen_hits->Write();
  error_vs_height_2d_chi2->Write();
  error_vs_height_2d_72->Write();
  error_chi2->Write();

  error_vs_height_2d->Write();
  error_vs_angle->Write();
  error_vs_drift->Write();
  error_vs_height_2d_full_cut->Write();
  error_vs_drift_2d_full_cut->Write();
  error_vs_angle_2d_full_cut->Write();

  z_difference_in_cell_hidden_hits_t5_height->Write();
  z_difference_in_cell_hidden_hits_t6_height->Write();
  z_difference_in_cell_hidden_hits_no_ppt_t5_height->Write();
  z_difference_in_cell_hidden_hits_no_ppt_t6_height->Write();

  drift_vs_angle->Write();
  drift_vs_height->Write();
  error_vs_energy->Write();

  z_difference_in_cell_hidden_hits_no_ppt_t5->Write();
  z_difference_in_cell_hidden_hits_no_ppt_t6->Write();
  t5t6_cell_1->Write();
  z_difference_in_cell_k_seen_hits_full->Write();
  z_difference_k_vs_normal->Write();
  //CD
  hist_of_cell_positions_seen_hits->Write();
  hist_of_cell_positions_hidden_hits->Write();


  xy_closest_approach_in_cell_seen_hits->Write();
  xy_closest_approach_in_cell_hidden_hits->Write();


  xy_closest_approach_in_cell_hidden_hits_t5_t6->Write();
  z_closest_approach_in_cell_hidden_hits_t5_t6->Write();
  xy_track_in_cell_hidden_hits_t5_t6->Write();
  xy_track_in_cell_hidden_hits_72->Write();

  hist_seen_hits_cell_numbers_count->Write();
  hist_hidden_hits_cell_numbers_count->Write();



  r_all_cells_seen_hits->Write();
  r_from_nearest_track_calc_all_cells_seen_hits->Write();

  xy_track_in_cell_hidden_hits->Write();
  xy_track_full_in_cell_seen_hits->Write();
  xy_track_in_cell_seen_hits->Write();
  xy_track_in_cell_seen_hits_72->Write();

  z_closest_approach_in_cell_seen_hits->Write();
  z_closest_approach_in_cell_hidden_hits->Write();

  z_difference_in_cell_seen_hits->Write();
  z_difference_in_cell_hidden_hits->Write();

  z_saved_hits->Write();

  z_difference_in_cell_anode_hits_1_4->Write();
  z_difference_in_cell_anode_hits_2_4->Write();
  z_difference_in_cell_anode_hits_2_3->Write();
  z_difference_in_cell_anode_hits_1_3->Write();
  z_saved_hits_anode_hits_1_4->Write();
  z_saved_hits_anode_hits_2_4->Write();
  z_saved_hits_anode_hits_2_3->Write();
  z_saved_hits_anode_hits_1_3->Write();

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


  for (auto hist : z_difference_in_cell_hidden_hits_no_ppt_individual) {
        hist->Write(); // Write each histogram to the file
  }

  for (auto hist : z_difference_in_cell_seen_hits_individual) {
        hist->Write(); // Write each histogram to the file
  }

  for (auto hist : z_difference_in_cell_hidden_hits_individual) {
        hist->Write(); // Write each histogram to the file
  }

  for (auto hist : t5_t6_hist_vec) {
        hist->Write(); // Write each histogram to the file
  }

  for (auto hist : t5_t6_hist_1d_vec) {
        hist->Write(); // Write each histogram to the file
  }

  for (auto hist : z_hits_1track_low_angle_ptd_hist_per_cell) {
        hist->Write(); // Write each histogram to the file
  }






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

std::cout<<"----------------------------Event number: ----------------------------"<<event_number<<std::endl;

if (event_number==0){

std::cout << "Timestamp: " << ts_seconds << " seconds and " << ts_ps << " picoseconds." << std::endl;

start_time_seconds = ts_seconds;
start_time_ps = ts_ps;
const int run_number = eh.get_id().get_run_number();
std::cout<<"Run number: "<<run_number<<std::endl;
std::cout<<"Start time: "<<start_time_seconds<<std::endl;
std::cout<<"Start time ps: "<<ts_ps<<std::endl;

plasma_prop_times_file.open(("/sps/nemo/scratch/spratt/Falaise_testing/simulations/simulation_code_final/vert_pos_final/constant_pos_analysis/"+to_string(run_number)+"/peak_plasma_prop_times.dat").c_str());
int i=0;
string line;
while (getline(plasma_prop_times_file, line)) {
    plasma_prop_times[i]=std::stod(line);
    i+=1;
  }
  std::cout<<"Processed run number: "<<run_number<<"   plasma prop times"<<std::endl;

plasma_prop_times_file.close();


plasma_prop_times_file_single.open(("/sps/nemo/scratch/spratt/Falaise_testing/simulations/simulation_code_final/vert_pos_final/constant_pos_analysis/"+to_string(run_number)+"/peak_plasma_prop_times_single.dat").c_str());
i=0;
while (getline(plasma_prop_times_file_single, line)) {
    plasma_prop_times_single[i]=std::stod(line);
    i+=1;
  }
  std::cout<<"Processed run number: "<<run_number<<"   plasma prop times single"<<std::endl;


plasma_prop_times_file_single.close();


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


////////////////////////////////////  
////////////////////////////////////
////////////////////////////////////OPEN PTD BANK AND STORE INFO ABOUT CALO AND TRACKER HITS IN HIT ID
////////////////////////////////////
////////////////////////////////////
  const snemo::datamodel::particle_track_data & PTD = event.get<snemo::datamodel::particle_track_data>("PTD");
  const snemo::datamodel::calibrated_data & CD = event.get<snemo::datamodel::calibrated_data>("CD");
  const snemo::datamodel::precalibrated_data & pCD = event.get<snemo::datamodel::precalibrated_data>("pCD");
  const snemo::datamodel::unified_digitized_data & UDD = event.get<snemo::datamodel::unified_digitized_data>("UDD");
  

  vector<double> hit_vec;

  vector<int> tracker_IDs_UDD;

  vector<int> tracker_IDs_PTD[20];
  vector<double> z_values_ptd[20];
  vector<double> r_values_ptd[20];
  vector<geomtools::vector_3d> last_point_vec;
  vector<geomtools::vector_3d> last_direction_vec;
  vector<geomtools::vector_3d> first_direction_vec;

//////////////////////////////////////////////////////////////////
////////////////////////UDD VARIABLES/////////////////////////////      LOOP 1 START--------------------------------------------------
//////////////////////////////////////////////////////////////////

if (!event.has("UDD"))
  {
    return dpp::base_module::PROCESS_SUCCESS;
  }



//FOR UDD - REVERT IF WANT TO GO BACK TO THIS STRUCTURE
const auto & cd_tracker_hits = CD.tracker_hits();//get UDD tracker hits
const auto & pcd_tracker_hits = pCD.tracker_hits();//get UDD tracker hits
const auto & udd_tracker_hits = UDD.get_tracker_hits();//get UDD tracker hits

for (const auto & udd_tracker_hit : udd_tracker_hits){

/////////get geom id for all hits
  const geomtools::geom_id & udd_tracker_geom_id = udd_tracker_hit->get_geom_id();
  int tracker_id_UDD = snemo::datamodel::gg_num(udd_tracker_geom_id);
  tracker_IDs_UDD.push_back(tracker_id_UDD);
	}

// //REPLACED WITH CD BANK
// const auto & udd_tracker_hits = CD.tracker_hits();//get UDD tracker hits
// for (const auto & udd_tracker_hit : udd_tracker_hits){
//    if ( udd_tracker_hit->get_auxiliaries().has_key("pCD.parent") ) {
//   const int pCD_index = udd_tracker_hit->get_auxiliaries().fetch_integer("pCD.parent");
//   ///GET TRACKER HIT
//   const auto & pcd_tracker_hit = pCD.tracker_hits().at(pCD_index);
//   const geomtools::geom_id & tracker_id_cd_ = pcd_tracker_hit->get_geom_id();
//   int tracker_id_UDD = snemo::datamodel::gg_num(tracker_id_cd_);
//   tracker_IDs_CD.push_back(tracker_id_cd);}
//   tracker_IDs_UDD.push_back(tracker_id_UDD);
// 	}


//////////////////////////////////////////////////////////////////
/////////////////GET PTD VARIABLES////////////////////////////////   LOOP 3 START--------------------------------------------------
//////////////////////////////////////////////////////////////////
int particle_number = 0;
for (const datatools::handle<snemo::datamodel::particle_track> & particle : PTD.particles()) {

  
  const auto& calorimeter_hits = particle->get_associated_calorimeter_hits();
  ////GET TRACK INFO
    const snemo::datamodel::tracker_trajectory &trajectory = particle->get_trajectory();
    const auto& track_length = trajectory.get_pattern().get_shape().get_length();
    geomtools::vector_3d first_direction = trajectory.get_pattern().get_first_direction();
    geomtools::vector_3d last_direction = trajectory.get_pattern().get_last_direction();
    geomtools::vector_3d last_point = trajectory.get_pattern().get_last();
    geomtools::vector_3d first_point = trajectory.get_pattern().get_first();

    //const auto chi2_track = trajectory.get_pattern().has_chi2();

    double angle = calculate_angle_to_z_axis(first_point.x(),first_point.y(),first_point.z(),last_point.x(),last_point.y(),last_point.z());
    vector<double> calo_times={};
    vector<double> calo_energies={};
    //CALO INFO FROM PTD
    for (const auto & calo_hit : calorimeter_hits){
    const double calo_energy_PTD = calo_hit->get_energy() / CLHEP::MeV; 
    calo_energy_1track_ptd->Fill(calo_energy_PTD);
    double calo_time = calo_hit->get_time();
    //std::cout<<"Calo time from PTD: "<<calo_time<<std::endl;
    calo_times.push_back(calo_time);
    calo_energies.push_back(calo_energy_PTD);
    }

    double vx = last_direction.x();
    double vy = last_direction.y();
    double vz = last_direction.z();
    double vfx = first_direction.x();
    double vfy = first_direction.y();
    double vfz = first_direction.z();
    double px = last_point.x();
    double py = last_point.y();
    double pz = last_point.z();

    last_point_vec.push_back(last_point);
    last_direction_vec.push_back(last_direction);
    first_direction_vec.push_back(first_direction);


///////TRACKER PLOT GENERAL
if (vfx==vx && vfy==vy && vfz==vz){

  double a_ = vy*pow(vx,-1);
  double xoo = first_point.x();
  double yoo = first_point.y();
  double b_ = yoo - (xoo*a_);

  double track_length_in_xy = sqrt(pow(first_point.x()-last_point.x(),2)+pow(first_point.y()-last_point.y(),2));
  int no_points = int(track_length_in_xy*100);
  for (int i = 0; i < no_points; ++i) {
    double x_point = first_point.x() + i*(first_point.x() - first_point.x())*pow(no_points-1,-1);
    double y_point = x_point*a_+b_;
    xy_tracker_full_seen_hits->Fill(x_point, y_point, 1);
    }
if (event_number<1000){
  log_file<<event_number<<" "<<particle_number<<" "<<vx<<" "<<vy<<" "<<vz<<" "<<first_point.x()<<" "<<last_point.x()<<endl;
  }

}


  ////LOOP OVER TRACKS
  const auto& tracker_hits_ptd = trajectory.get_cluster().hits();
  for (const auto & tracker_hit_ptd : tracker_hits_ptd) {
    

     const int pCD_index = tracker_hit_ptd->get_auxiliaries().fetch_integer("pCD.parent");
    //get tracker hit
    const auto & pcd_tracker_hit = pCD.tracker_hits().at(pCD_index);

      //get cell num info
      int tracker_id = tracker_hit_ptd->get_side()*9*113+tracker_hit_ptd->get_row()*9+tracker_hit_ptd->get_layer();
      tracker_IDs_PTD[particle_number].push_back(tracker_id);

      hist_seen_hits_cell_numbers_count->Fill(tracker_id);

double drift_time=-2000;
///////////////////////////GET DRIFT TIME INFO
  if ( tracker_hit_ptd->get_auxiliaries().has_key("pCD.parent") ) {
  
    //if tracker hit has bottom cathode timestamp
    if (pcd_tracker_hit->has_bottom_cathode_drift_time() && pcd_tracker_hit->has_top_cathode_drift_time() && tracker_hit_ptd->has_anode_time()) {
  
      double bot_ts = pcd_tracker_hit->get_bottom_cathode_drift_time();
      double top_ts = pcd_tracker_hit->get_top_cathode_drift_time();
      double anode_ts = tracker_hit_ptd->get_anode_time();

      double time_of_anode_ts_from_run_start = anode_ts+current_time_us;
      
      if (calo_times.size()==1) {
        drift_time = anode_ts-calo_times.at(0);
      }
    }}







///////////////////////////PLOTTING CELL POSITIONS

    double x_pos_anode_of_cell =-1;
    double y_pos_anode_of_cell =-1;

    if (tracker_hit_ptd->get_side()==0){
      x_pos_anode_of_cell = 22+1.5+1.975+58+44*(tracker_hit_ptd->get_layer());}
    if (tracker_hit_ptd->get_side()==1){
      x_pos_anode_of_cell = -22-1.5-1.975-58-44*(tracker_hit_ptd->get_layer());}

    y_pos_anode_of_cell = (tracker_hit_ptd->get_row()-56)*44;

    // hist_of_cell_positions->Fill(x_pos_anode_of_cell,y_pos_anode_of_cell,1);

    hist_of_cell_positions_seen_hits->Fill(tracker_hit_ptd->get_x(),tracker_hit_ptd->get_y(),1);


    double x_pos_wire = tracker_hit_ptd->get_x();
    double y_pos_wire = tracker_hit_ptd->get_y();
      //////////////////////////////////////////////////

      double z_hit_ptd = - 1000;
      double r_hit_ptd = - 1000;

      //get pos info

      z_hit_ptd = tracker_hit_ptd->get_z();
      double z_hit_ptd_error = tracker_hit_ptd->get_sigma_z();
      r_hit_ptd = tracker_hit_ptd->get_r();

      z_values_ptd[particle_number].push_back(z_hit_ptd);
      r_values_ptd[particle_number].push_back(r_hit_ptd);

      /////////////////////////////////////////////////////////////////////////////

      if (vfx==vx && vfy==vy && vfz==vz){
      //if (does_line_pass_through_box(x_pos_wire-22,x_pos_wire+22,y_pos_wire-22,y_pos_wire+22,vx,vy,vz,px,py,pz) && vfx==vx && vfy==vy && vfz==vz){
      
        std::cout<<"Line does pass through box PTD"<<std::endl;



 
      vector<double> pos = calc_z_closest_approach(x_pos_wire,y_pos_wire,vx,vy,vz,px,py,pz);
      

      double x_point_max = x_pos_wire+50;
      double x_point_min = x_pos_wire-50;
      for (int i = 0; i < 100; ++i) {
        double x_point = x_point_min + i*(x_point_max - x_point_min)/99;
        double a =pos.at(3);
        double b =pos.at(4);
        double y_point = x_point*a+b;
        xy_track_in_cell_seen_hits->Fill(x_point - x_pos_wire, y_point-y_pos_wire, 1);
        if (tracker_id==1944){
          xy_track_in_cell_seen_hits_72->Fill(x_point - x_pos_wire, y_point-y_pos_wire, 1);
          std::cout<<"x_pos_wire72: "<< x_pos_wire<<"  y_pos_wire72: "<<y_pos_wire<<std::endl;
        }
        }

      x_point_max = x_pos_wire+22;
      x_point_min = x_pos_wire-22;
      for (int i = 0; i < 100; ++i) {
        double x_point = x_point_min + i*(x_point_max - x_point_min)/99;
        double a =pos.at(3);
        double b =pos.at(4);
        double y_point = x_point*a+b;
        xy_track_full_in_cell_seen_hits->Fill(x_point, y_point, 1);
        }

      double r_track = sqrt(pow(pos.at(0)-x_pos_wire,2)+pow(pos.at(1)-y_pos_wire,2));

      r_all_cells_seen_hits->Fill(r_hit_ptd,1);
      r_from_nearest_track_calc_all_cells_seen_hits->Fill(r_track,1);

      xy_closest_approach_in_cell_seen_hits->Fill(pos.at(0)-x_pos_wire,pos.at(1)-y_pos_wire,1);
      z_closest_approach_in_cell_seen_hits->Fill(pos.at(2),1);

      z_difference_in_cell_seen_hits->Fill(z_hit_ptd - pos.at(2),1);
      z_difference_in_cell_seen_hits_individual[tracker_id]->Fill(z_hit_ptd - pos.at(2),1);


      if (pcd_tracker_hit->has_bottom_cathode_drift_time() && !pcd_tracker_hit->has_top_cathode_drift_time() && tracker_hit_ptd->has_anode_time()) {
        error_vs_height_2d_ptd_bot_ts_only->Fill(z_hit_ptd - pos.at(2),z_hit_ptd,1);
        error_ptd_bot_ts_only->Fill(z_hit_ptd - pos.at(2),1);
      }

      if (!pcd_tracker_hit->has_bottom_cathode_drift_time() && pcd_tracker_hit->has_top_cathode_drift_time() && tracker_hit_ptd->has_anode_time()) {
        error_vs_height_2d_ptd_top_ts_only->Fill(z_hit_ptd - pos.at(2),z_hit_ptd,1);
        error_ptd_top_ts_only->Fill(z_hit_ptd - pos.at(2),1);
      }


      hist_of_cell_positions_seen_hits->Fill(x_pos_wire,y_pos_wire,1);

      double chi_square_hit = (z_hit_ptd-pos.at(2))*pow(z_hit_ptd_error,-1);

      error_vs_height_2d_chi2->Fill(chi_square_hit,z_hit_ptd,1);
      error_chi2->Fill(chi_square_hit,1);
      
      error_vs_height_2d->Fill(z_hit_ptd - pos.at(2),z_hit_ptd,1);
      error_vs_angle->Fill(z_hit_ptd - pos.at(2),angle,1);
      error_vs_drift->Fill(z_hit_ptd - pos.at(2),drift_time,1);

      if (tracker_id==72){
        error_vs_height_2d_72->Fill(z_hit_ptd - pos.at(2),z_hit_ptd,1);
      }

      if (drift_time>-200 && drift_time<700){
      if (angle<1.6580 && angle>1.4835){//10 deg angle cut
      error_vs_height_2d_full_cut->Fill(z_hit_ptd - pos.at(2),z_hit_ptd,1);
      }}

      if (z_hit_ptd>-200 && z_hit_ptd<200){
      if (angle<1.6580 && angle>1.4835){//10 deg angle cut
      error_vs_drift_2d_full_cut->Fill(z_hit_ptd - pos.at(2),drift_time,1);
      }}


      if (z_hit_ptd>-1350 && z_hit_ptd<-1200){
      error_vs_angle_2d_full_cut->Fill(z_hit_ptd - pos.at(2),angle,1);
      }

      if (z_hit_ptd<1350 && z_hit_ptd>1200){
      error_vs_angle_2d_full_cut->Fill(z_hit_ptd - pos.at(2),angle,1);
      }


      
      drift_vs_angle->Fill(angle,drift_time);
      drift_vs_height->Fill(z_hit_ptd,drift_time);


      if (calo_energies.size()==1){
      error_vs_energy->Fill(z_hit_ptd - pos.at(2),calo_energies.at(0));
      }
      
    ///Height correction formula effect
    //double z_corrected_term = (bot_ts-top_ts)*pow((top_ts+bot_ts),-1);
    //double z_corrected_term = z_hit_ptd*pow(2770,-1);
    double leff = 2760;
    double k = 0.02*pow(leff,-1);
    double shift_term = k*leff*0.5*z_hit_ptd*(1-abs(z_hit_ptd*2*pow(leff,-1)));
    double z_corrected = z_hit_ptd - shift_term;
    // std::cout<<"------"<<std::endl;
    // std::cout<<"shift "<<shift_term<<std::endl;
    // std::cout<<"z hit ptd "<<z_hit_ptd<<std::endl;
    // std::cout<<"z corrected "<<z_corrected<<std::endl;
    
    z_difference_in_cell_k_seen_hits_full->Fill(z_corrected-pos.at(2),1);
    z_difference_k_vs_normal->Fill(z_corrected - z_hit_ptd,1);
    
      }

      else {std::cout<<"NOOOO  Line does pass through box PTD"<<std::endl;}
      /////////////////////////////////////////////////////////////////////////////


  }
  particle_number+=1;
  std::cout<<particle_number<<" particles processed in event: "<<event_number<<std::endl;
  }


//                                                                                      LOOP 3 END--------------------------------------------------

//////////////////////////////////////////////////////////////////////////////////////
////////////SUM OVER CD TO LOOK FOR EXTRA 'MISSED' ACTIVATED TRACKER CELLS////////////
//////////////////////////////////////////////////////////////////////////////////////

    std::vector<int> not_in_ptd;
    std::vector<int> not_in_ptd_particle_number;
//std::cout<<"Checking UDD tracker hits not in PTD bank for event: "<<event_number<<std::endl;
    // Check each number in tracker_IDs_CD
    for (int id_UDD : tracker_IDs_UDD) {
      //std::cout<<"Checking UDD tracker hit ID: "<<id_UDD<<std::endl;
        if (is_udd_in_ptd(tracker_IDs_PTD,id_UDD)==false) {
          for (int particle=0; particle<20; particle++){
              int counter_nearby_cells=0;
              for (int hit=0;hit<tracker_IDs_PTD[particle].size();hit++){
                int ptd_id = tracker_IDs_PTD[particle].at(hit);
               if (cells_next_to_each_other(id_UDD,ptd_id)==true){
                  counter_nearby_cells+=1;
               }}
              if (counter_nearby_cells>1){
                not_in_ptd.push_back(id_UDD);
                not_in_ptd_particle_number.push_back(particle);
                std::cout<<"Found UDD tracker hit not in PTD bank but close to PTD hits, UDD ID: "<<id_UDD<<" Particle number: "<<particle<<"  event: "<<event_number<<std::endl;
                continue;
              }}}}


//std::cout<<"Number of UDD tracker hits not in PTD: "<<not_in_ptd.size()<<std::endl;
 for (const auto & cd_tracker_hit : cd_tracker_hits)
	{

  if ( cd_tracker_hit->get_auxiliaries().has_key("UDD.parent") ) {
  const int UDD_index = cd_tracker_hit->get_auxiliaries().fetch_integer("UDD.parent");
  const int pCD_index = cd_tracker_hit->get_auxiliaries().fetch_integer("pCD.parent");
  ///GET TRACKER HIT
  const auto & udd_tracker_hit = UDD.get_tracker_hits().at(UDD_index);
  const auto & pcd_tracker_hit_ = pCD.tracker_hits().at(pCD_index);



  const geomtools::geom_id & udd_tracker_geom_id = udd_tracker_hit->get_geom_id();
  int tracker_id_UDD = snemo::datamodel::gg_num(udd_tracker_geom_id);
  int udd_geom_side = udd_tracker_geom_id.get(1);
  int udd_geom_row = udd_tracker_geom_id.get(2);
  int udd_geom_layer = udd_tracker_geom_id.get(3);

  const auto & udd_tracker_front_times = udd_tracker_hit->get_times().front();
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

  counter_hits+=1;

  if (udd_tracker_front_times.has_anode_time(R0)){
    t0_udd = udd_tracker_front_times.get_anode_time(R0) * TRACKER_TDC2nSEC;
    counter_t0+=1;}

  if (udd_tracker_front_times.has_anode_time(R1)){
    t1_udd = udd_tracker_front_times.get_anode_time(R1) * TRACKER_TDC2nSEC;
    counter_t1+=1;}

  if (udd_tracker_front_times.has_anode_time(R2)){
    t2_udd = udd_tracker_front_times.get_anode_time(R2) * TRACKER_TDC2nSEC;
    counter_t2+=1;}

  if (udd_tracker_front_times.has_anode_time(R3)){
    t3_udd = udd_tracker_front_times.get_anode_time(R3) * TRACKER_TDC2nSEC;
    counter_t3+=1;}

  if (udd_tracker_front_times.has_anode_time(R4)){
    t4_udd = udd_tracker_front_times.get_anode_time(R4) * TRACKER_TDC2nSEC;
    counter_t4+=1;}

  if (udd_tracker_front_times.has_bottom_cathode_time()){
    t5_udd = udd_tracker_front_times.get_bottom_cathode_time() * TRACKER_TDC2nSEC;
    counter_t5+=1;}

  if (udd_tracker_front_times.has_top_cathode_time()){
    t6_udd = udd_tracker_front_times.get_top_cathode_time() * TRACKER_TDC2nSEC;
    counter_t6+=1;}

  if (pcd_tracker_hit_->has_bottom_cathode_drift_time()==false && udd_tracker_front_times.has_bottom_cathode_time() && udd_tracker_front_times.has_anode_time(R0)){
    std::cout<<"INCONSISTENT TS ***************------**********"<<std::endl;
  }

    

  std::cout<<"ts:     ---"<<(t6_udd-t0_udd)<<"  "<<(t5_udd-t0_udd)<<"  "<<t0_udd<<std::endl;

   t5_t6_hist_vec[tracker_id_UDD]->Fill((t6_udd-t0_udd),(t5_udd-t0_udd),1);

   t5_t6_hist_1d_vec[tracker_id_UDD]->Fill((t6_udd-t0_udd),1);
   t5_t6_hist_1d_vec[tracker_id_UDD]->Fill((t5_udd-t0_udd),1);

   if (tracker_id_UDD==1994){

    std::cout<<"*******  SPECIAL CELL ******** ts:  "<<t6_udd-t0_udd<<"  "<<t5_udd-t0_udd<<"  "<<t0_udd<<std::endl;

   }


  for (int hit=0;hit<not_in_ptd.size();hit++){
    if (tracker_id_UDD==not_in_ptd.at(hit)){

      hist_hidden_hits_cell_numbers_count->Fill(tracker_id_UDD);

  if ((udd_tracker_front_times.has_anode_time(R0) && udd_tracker_front_times.has_anode_time(R1) && udd_tracker_front_times.has_anode_time(R2) &&
       udd_tracker_front_times.has_anode_time(R3) && udd_tracker_front_times.has_anode_time(R4) &&
       udd_tracker_front_times.has_bottom_cathode_time() && udd_tracker_front_times.has_top_cathode_time())==true){
         counter_good_hits+=1;
       }

    if ((udd_tracker_front_times.has_anode_time(R0) && udd_tracker_front_times.has_bottom_cathode_time() && udd_tracker_front_times.has_top_cathode_time())==true){
         usable_hit+=1;
       }

    ////RECOVERING HITS USING PPT AND ONE T5 OR T6
    double ppt = plasma_prop_times[tracker_id_UDD]-1000;
    double ppt_single = plasma_prop_times_single[tracker_id_UDD]-1000;
    double H=2760;
    std::cout<<"PPT  "<<ppt<<std::endl;

    double z_single_ts = -1;

    if (ppt>200){
    if (t5_udd!=-100 && t6_udd==-100 && t0_udd!=-100){
        double t5 = (t5_udd-t0_udd);
        if (t5<ppt){
        z_single_ts = H*0.5*(2*(t5)-ppt)*pow((ppt),-1);
        counter_hits_gained_simple+=1;
    }}

    if (t6_udd!=-100 && t5_udd==-100 && t0_udd!=-100){
      double t6 = (t6_udd-t0_udd);
      if (t6<ppt){
       z_single_ts = -H*0.5*(2*(t6)-ppt)*pow((ppt),-1);
       counter_hits_gained_simple+=1;
    }}}

    double ppt_fake = ppt_single; //FAKE PPT VALUE TO SEE IF MORE HITS CAN BE RECOVERED
    double z_single_ts_noppt = -1;
    if (ppt<200){
      if (t5_udd!=-100 && t6_udd==-100 && t0_udd!=-100){
        double t5 = (t5_udd-t0_udd);
        if (t5<ppt_fake){
        z_single_ts_noppt = H*0.5*(2*(t5)-ppt_fake)*pow((ppt_fake),-1);
        counter_hits_gained_no_ppt_simple+=1;
      }}
      if (t6_udd!=-100 && t5_udd==-100 && t0_udd!=-100){
        double t6 = (t6_udd-t0_udd);
        if (t6<ppt_fake){
        z_single_ts_noppt = -H*0.5*(2*(t6)-ppt_fake)*pow((ppt_fake),-1);
        counter_hits_gained_no_ppt_simple+=1;
      }
    }}

    geomtools::vector_3d track_direction = last_direction_vec.at(not_in_ptd_particle_number.at(hit));
    geomtools::vector_3d first_direction = first_direction_vec.at(not_in_ptd_particle_number.at(hit));
    geomtools::vector_3d track_point = last_point_vec.at(not_in_ptd_particle_number.at(hit));

    double vx = track_direction.x();
    double vy = track_direction.y();
    double vz = track_direction.z();
    double vfx = first_direction.x();
    double vfy = first_direction.y();
    double vfz = first_direction.z();
    double px = track_point.x();
    double py = track_point.y();
    double pz = track_point.z();

    double x_pos_wire = cd_tracker_hit->get_x();
    double y_pos_wire = cd_tracker_hit->get_y();

   //print how hits that are in udd bank that appear like they should be in ptd bank but arn't
   std::cout<<"total "<<counter_hits<<"  usable hits "<<usable_hit*pow(counter_hits,-1)<<"  good hits  "<<counter_good_hits*pow(counter_hits,-1)<<" hits gained  "<<counter_hits_gained_simple*pow(counter_hits,-1)<<"  t0 "<<counter_t0*pow(counter_hits,-1)<<"  t1 "<<counter_t1*pow(counter_hits,-1)<<"  t2 "<<counter_t2*pow(counter_hits,-1)<<"  t3 "<<counter_t3*pow(counter_hits,-1)<<"  t4 "<<counter_t4*pow(counter_hits,-1)<<"  t5 "<<counter_t5*pow(counter_hits,-1)<<"  t6 "<<counter_t6*pow(counter_hits,-1)<<std::endl;

   // if (does_line_pass_through_box(x_pos_wire-22,x_pos_wire+22,y_pos_wire-22,y_pos_wire+22,vx,vy,vz,px,py,pz) && vfx==vx && vfy==vy && vfz==vz){
     if (vfx==vx && vfy==vy && vfz==vz){
      std::cout<<"Line does pass through box UDD"<<std::endl;

    

    vector<double> pos = calc_z_closest_approach(x_pos_wire,y_pos_wire,vx,vy,vz,px,py,pz);

    double x_pos_in_cell = pos.at(0)-x_pos_wire;
    double y_pos_in_cell = pos.at(1)-y_pos_wire;

    xy_closest_approach_in_cell_hidden_hits->Fill(x_pos_in_cell,y_pos_in_cell,1);
    z_closest_approach_in_cell_hidden_hits->Fill(pos.at(2),1);

    double x_point_max = x_pos_wire+50;
    double x_point_min = x_pos_wire-50;
    for (int i = 0; i < 100; ++i) {
      double x_point = x_point_min + i*(x_point_max - x_point_min)/99;
      double a =pos.at(3);
      double b =pos.at(4);
      double y_point = x_point*a+b;
      xy_track_in_cell_hidden_hits->Fill(x_point - x_pos_wire, y_point-y_pos_wire, 1);
    }

    ////RECOVERING HITS USING PPT AND ONE T5 OR T6
    if (z_single_ts!=-1){

    t5t6_count[tracker_id_UDD]+=1;

    xy_closest_approach_in_cell_hidden_hits_t5_t6->Fill(x_pos_in_cell,y_pos_in_cell,1);
    z_closest_approach_in_cell_hidden_hits_t5_t6->Fill(pos.at(2),1);

    x_point_max = x_pos_wire+50;
    x_point_min = x_pos_wire-50;
    for (int i = 0; i < 100; ++i) {
      double x_point = x_point_min + i*(x_point_max - x_point_min)/99;
      double a =pos.at(3);
      double b =pos.at(4);
      double y_point = x_point*a+b;
      xy_track_in_cell_hidden_hits_t5_t6->Fill(x_point - x_pos_wire, y_point-y_pos_wire, 1);
              if (tracker_id_UDD==1944){
          xy_track_in_cell_hidden_hits_72->Fill(x_point - x_pos_wire, y_point-y_pos_wire, 1);
        }
    }

    z_difference_in_cell_hidden_hits->Fill(z_single_ts - pos.at(2),1);
    z_difference_in_cell_hidden_hits_individual[tracker_id_UDD]->Fill(z_single_ts - pos.at(2),1);
    z_saved_hits->Fill(z_single_ts,1);
    if (t5_udd==-100){
        z_difference_in_cell_hidden_hits_t6_height->Fill(z_single_ts - pos.at(2),z_single_ts);
        std::cout<<"*****z_single_ts  "<<z_single_ts<<" z_closest_approach " <<pos.at(2)<<"  t6 "<<(t6_udd-t0_udd)*pow(10,-6)<<std::endl;}
    if (t6_udd==-100){
        z_difference_in_cell_hidden_hits_t5_height->Fill(z_single_ts - pos.at(2),z_single_ts);
        std::cout<<"*****z_single_ts  "<<z_single_ts<<" z_closest_approach " <<pos.at(2)<<"  t5 "<<(t5_udd-t0_udd)*pow(10,-6)<<std::endl;}
    }

    if (z_single_ts_noppt!=-1 ){//&& x_pos_in_cell>-22 && x_pos_in_cell<22 && y_pos_in_cell>-22 && y_pos_in_cell<22){//changed to see the effect in the dist!

    t5t6_count_noppt[tracker_id_UDD]+=1;

    xy_closest_approach_in_cell_hidden_hits_t5_t6->Fill(x_pos_in_cell,y_pos_in_cell,1);
    z_closest_approach_in_cell_hidden_hits_t5_t6->Fill(pos.at(2),1);

    x_point_max = x_pos_wire+50;
    x_point_min = x_pos_wire-50;
    for (int i = 0; i < 100; ++i) {
      double x_point = x_point_min + i*(x_point_max - x_point_min)/99;
      double a =pos.at(3);
      double b =pos.at(4);
      double y_point = x_point*a+b;
      xy_track_in_cell_hidden_hits_t5_t6->Fill(x_point - x_pos_wire, y_point-y_pos_wire, 1);
    }

    z_difference_in_cell_hidden_hits_individual[tracker_id_UDD]->Fill(z_single_ts_noppt - pos.at(2),1);
    z_saved_hits->Fill(z_single_ts_noppt,1);
    if (t5_udd==-100){
      z_difference_in_cell_hidden_hits_no_ppt_t6->Fill(z_single_ts_noppt - pos.at(2),1);
      z_difference_in_cell_hidden_hits_no_ppt_t6_height->Fill(z_single_ts_noppt - pos.at(2),z_single_ts_noppt,1);
        std::cout<<"*****z_single_ts  "<<z_single_ts<<" z_closest_approach " <<pos.at(2)<<"  t6 "<<(t6_udd-t0_udd)*pow(10,-6)<<std::endl;
        }

    if (t6_udd==-100){
      z_difference_in_cell_hidden_hits_no_ppt_t5->Fill(z_single_ts_noppt - pos.at(2),1);
      z_difference_in_cell_hidden_hits_no_ppt_t5_height->Fill(z_single_ts_noppt - pos.at(2),z_single_ts_noppt,1);
        std::cout<<"*****z_single_ts  "<<z_single_ts<<" z_closest_approach " <<pos.at(2)<<"  t5 "<<(t5_udd-t0_udd)*pow(10,-6)<<std::endl;}
    }



    





    ////RECOVERING HITS USING ANODE TIMES
    double z_anode_ts = -1;
    if (t5_udd==-100 || t6_udd==-100 ){
      if (t0_udd!=-100 && x_pos_in_cell>-22 && x_pos_in_cell<22 && y_pos_in_cell>-22 && y_pos_in_cell<22){
          if (t1_udd!=-100 && t3_udd!=-100 && t1_udd!=t3_udd){
            double ttop = (t3_udd-t0_udd);
            double tbot = (t1_udd-t0_udd);
            z_anode_ts = H*0.5*(ttop-tbot)*pow((ttop+tbot),-1);
            if (abs(z_anode_ts)<1300  ){
            z_difference_in_cell_anode_hits_1_3->Fill(z_anode_ts - pos.at(2),1);
            z_saved_hits_anode_hits_1_3->Fill(z_anode_ts,1);}
            }

          if (t2_udd!=-100 && t4_udd!=-100 && t2_udd!=t4_udd){
            double ttop = (t4_udd-t0_udd);
            double tbot = (t2_udd-t0_udd);
            z_anode_ts = H*0.5*(ttop-tbot)*pow((ttop+tbot),-1);
            if (abs(z_anode_ts)<1300 ){
            z_difference_in_cell_anode_hits_2_4->Fill(z_anode_ts - pos.at(2),1);
            z_saved_hits_anode_hits_2_4->Fill(z_anode_ts,1);}
            }

          if (t1_udd!=-100 && t4_udd!=-100 && t1_udd!=t4_udd){
            double ttop = (t4_udd-t0_udd);
            double tbot = (t1_udd-t0_udd);
            z_anode_ts = H*0.5*(ttop-tbot)*pow((ttop+tbot),-1);
            if (abs(z_anode_ts)<1300 ){
            z_difference_in_cell_anode_hits_1_4->Fill(z_anode_ts - pos.at(2),1);
            z_saved_hits_anode_hits_1_4->Fill(z_anode_ts,1);}

          }

          if (t2_udd!=-100 && t3_udd!=-100 && t2_udd!=t3_udd){
            double ttop = (t4_udd-t0_udd);
            double tbot = (t3_udd-t0_udd);
            z_anode_ts = H*0.5*(ttop-tbot)*pow((ttop+tbot),-1);
            if (abs(z_anode_ts)<1300 ){
            z_difference_in_cell_anode_hits_2_3->Fill(z_anode_ts - pos.at(2),1);
            z_saved_hits_anode_hits_2_3->Fill(z_anode_ts,1);}

          }
      }}


    hist_of_cell_positions_hidden_hits->Fill(x_pos_wire,y_pos_wire,1);


    std::cout<<"closest hit posx "<<pos.at(0)<<"  closest hit posy "<<pos.at(1)<<"  x_pos_wire  "<<x_pos_wire<<"  y_pos_wire  "<<y_pos_wire<<std::endl;
    
    }

    else{std::cout<<"NNNOOOOO   Line does pass through box PTD"<<std::endl;}
    
    //do we know position of each cell in the geometry?????

    // double x_cell = ;
    // double y_cell = ;
    // difference_from_track = (z_single_ts - calculate_z(tracker_hit_ptd->get_x(),tracker_hit_ptd->get_y(),track_direction.x(),track_direction.y(),track_direction.z(),last_point.x(),last_point.y(),last_point.z()));


//calc z function is completly wrong here!


    // //manually calculate z value from timestamps
    // double z_man = 2.945*100*0.5*(bot_ts-top_ts)*pow((top_ts+bot_ts),-1);
    // //have set assumption of the height here - assumption that needs to be tested!
    // //calculate corrected z using k
    // double z_corrected_term = (bot_ts-top_ts)*pow((top_ts+bot_ts),-1);
    // double leff = 2.945*100;
    // double k = 0.015*0.01;
    // double z_corrected = leff*0.5*z_corrected_term - k*pow(leff,2)*0.25*z_corrected_term*(1-abs(z_corrected_term));
    // //find corresponding value of z to track passing through the cell
    // double z_track = calculate_z(tracker_hit_ptd->get_x(),tracker_hit_ptd->get_y(),first_direction.x(),first_direction.y(),first_direction.z(),last_point.x(),last_point.y(),last_point.z());



	}}}}


// //std::cout<<"Number of UDD tracker hits not in PTD: "<<not_in_ptd.size()<<std::endl;
//  for (const auto & udd_tracker_hit : udd_tracker_hits)
// 	{
// 	  const geomtools::geom_id & udd_tracker_geom_id = udd_tracker_hit->get_geom_id();
//     int tracker_id_UDD = snemo::datamodel::gg_num(udd_tracker_geom_id);
//     int udd_geom_side = udd_tracker_geom_id.get(1);
//     int udd_geom_row = udd_tracker_geom_id.get(2);
//     int udd_geom_layer = udd_tracker_geom_id.get(3);

//   for (int hit=0;hit<not_in_ptd.size();hit++){
//     if (tracker_id_UDD==not_in_ptd.at(hit)){

//   const auto & udd_tracker_front_times = udd_tracker_hit->get_times().front();
//   const uint16_t R0 = snemo::datamodel::tracker_digitized_hit::ANODE_R0;
//   const uint16_t R1 = snemo::datamodel::tracker_digitized_hit::ANODE_R1;
//   const uint16_t R2 = snemo::datamodel::tracker_digitized_hit::ANODE_R2;
//   const uint16_t R3 = snemo::datamodel::tracker_digitized_hit::ANODE_R3;
//   const uint16_t R4 = snemo::datamodel::tracker_digitized_hit::ANODE_R4;

//   double t0_udd = -100;
//   double t1_udd = -100;
//   double t2_udd = -100;
//   double t3_udd = -100;
//   double t4_udd = -100;
//   double t5_udd = -100;
//   double t6_udd = -100;

//   counter_hits+=1;

//   if (udd_tracker_front_times.has_anode_time(R0)){
//     t0_udd = udd_tracker_front_times.get_anode_time(R0) * TRACKER_TDC2SEC;
//     counter_t0+=1;}

//   if (udd_tracker_front_times.has_anode_time(R1)){
//     t1_udd = udd_tracker_front_times.get_anode_time(R1) * TRACKER_TDC2SEC;
//     counter_t1+=1;}

//   if (udd_tracker_front_times.has_anode_time(R2)){
//     t2_udd = udd_tracker_front_times.get_anode_time(R2) * TRACKER_TDC2SEC;
//     counter_t2+=1;}

//   if (udd_tracker_front_times.has_anode_time(R3)){
//     t3_udd = udd_tracker_front_times.get_anode_time(R3) * TRACKER_TDC2SEC;
//     counter_t3+=1;}

//   if (udd_tracker_front_times.has_anode_time(R4)){
//     t4_udd = udd_tracker_front_times.get_anode_time(R4) * TRACKER_TDC2SEC;
//     counter_t4+=1;}

//   if (udd_tracker_front_times.has_bottom_cathode_time()){
//     t5_udd = udd_tracker_front_times.get_bottom_cathode_time();
//     counter_t5+=1;}

//   if (udd_tracker_front_times.has_top_cathode_time()){
//     t6_udd = udd_tracker_front_times.get_top_cathode_time();
//     counter_t6+=1;}


//   if ((udd_tracker_front_times.has_anode_time(R0) && udd_tracker_front_times.has_anode_time(R1) && udd_tracker_front_times.has_anode_time(R2) &&
//        udd_tracker_front_times.has_anode_time(R3) && udd_tracker_front_times.has_anode_time(R4) &&
//        udd_tracker_front_times.has_bottom_cathode_time() && udd_tracker_front_times.has_top_cathode_time())==true){
//          counter_good_hits+=1;
//        }

//     if ((udd_tracker_front_times.has_anode_time(R0) && udd_tracker_front_times.has_bottom_cathode_time() && udd_tracker_front_times.has_top_cathode_time())==true){
//          usable_hit+=1;
//        }


//   //get info for the track that the hit is missed from
//    geomtools::vector_3d track_direction = first_direction_vec.at(not_in_ptd_particle_number.at(hit));

//   //print how hits that are in udd bank that appear like they should be in ptd bank but arn't
//    std::cout<<"total "<<counter_hits<<"  usable hits "<<usable_hit*pow(counter_hits,-1)<<"  good hits  "<<counter_good_hits*pow(counter_hits,-1)<<"  t0 "<<counter_t0*pow(counter_hits,-1)<<"  t1 "<<counter_t1*pow(counter_hits,-1)<<"  t2 "<<counter_t2*pow(counter_hits,-1)<<"  t3 "<<counter_t3*pow(counter_hits,-1)<<"  t4 "<<counter_t4*pow(counter_hits,-1)<<"  t5 "<<counter_t5*pow(counter_hits,-1)<<"  t6 "<<counter_t6*pow(counter_hits,-1)<<std::endl;

//     double ppt = 50000;
//     double H=2.7;

//     double z_single_ts = -1;

//     if (t5_udd==-100 && t6_udd!=-100){
//         z_single_ts = H*0.5*(2*t6_udd-ppt)*pow((ppt),-1);
//     }


//     if (t6_udd==-100 && t5_udd!=-100){
//        z_single_ts = H*0.5*(-2*t5_udd+ppt)*pow((ppt),-1);

//     }


//     // double x_pos_anode_of_cell =-1;
//     // double y_pos_anode_of_cell =-1;

//     // if (udd_geom_side==0){
//     //   x_pos_anode_of_cell = 22+1.5+1.975+44*(udd_geom_layer);
//     // }

//     // if (udd_geom_side==1){
//     //   x_pos_anode_of_cell = -22-1.5-1.975-44*(udd_geom_layer);
//     // }

//     // y_pos_anode_of_cell = (udd_geom_row-56)*44;

//     // hist_of_cell_positions->Fill(x_pos_anode_of_cell,y_pos_anode_of_cell,1);

//     //do we know position of each cell in the geometry?????

//     // double x_cell = ;
//     // double y_cell = ;
//     // difference_from_track = (z_single_ts - calculate_z(tracker_hit_ptd->get_x(),tracker_hit_ptd->get_y(),track_direction.x(),track_direction.y(),track_direction.z(),last_point.x(),last_point.y(),last_point.z()));


//     // //manually calculate z value from timestamps
//     // double z_man = 2.945*100*0.5*(bot_ts-top_ts)*pow((top_ts+bot_ts),-1);
//     // //have set assumption of the height here - assumption that needs to be tested!
//     // //calculate corrected z using k
//     // double z_corrected_term = (bot_ts-top_ts)*pow((top_ts+bot_ts),-1);
//     // double leff = 2.945*100;
//     // double k = 0.015*0.01;
//     // double z_corrected = leff*0.5*z_corrected_term - k*pow(leff,2)*0.25*z_corrected_term*(1-abs(z_corrected_term));
//     // //find corresponding value of z to track passing through the cell
//     // double z_track = calculate_z(tracker_hit_ptd->get_x(),tracker_hit_ptd->get_y(),first_direction.x(),first_direction.y(),first_direction.z(),last_point.x(),last_point.y(),last_point.z());



// 	}}}

//////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////

  event_number++;
  return dpp::base_module::PROCESS_SUCCESS;
}

// Implement check_omnums, are_vertex_positions_valid, and sort_vectors_by_time...









//const snemo::datamodel::tracker_trajectory &trajectory = track.get_trajectory();

    //            ptdparticle->set_track_length(trajectory.get_pattern().get_shape().get_length()





