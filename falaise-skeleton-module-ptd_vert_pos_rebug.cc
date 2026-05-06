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
#include "TSystem.h"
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
#include "TObject.h"
#include "TMath.h"
#include <falaise/snemo/datamodels/geomid_utils.h>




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
  bool ptd_details, has_an_electron_and_positron, has_SD_electron_and_positron, has_SD_two_electrons, opposite_side_e_gamma, same_side_elec, same_cluster_elec, has_a_same, ttd_details, sd_calo_details, sd_tracker_details;
  int event_number;
  int  cd_event_counter;
  bool cd_calo_details;
  bool cd_tracker_details;
  

  TFile *save_file;

  TH2D* angle_vs_plasma_prop_time;
  TH1* y_pos_general;
  TH1* y_pos_1track;
  TH1* y_pos_1track_energy_cut;
  TH1* energy_general;
  TH1* energy_1track;
  TH1* z_rec_z_track;
  TH1* plasma_prop_time;
  TH2D* plasma_prop_time_vs_z;
  TH1* z_z_corrected;
  TH1* z_rec_z_track_corrected;

    // Create a vector to hold histograms
  std::vector<TH1*> zrec_ztrack_cell;

  std::vector<TH2D*> angle_vs_plasma_prop_time_cell;
  


  int counter_tracks_per_event[16] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
  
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
        std::cerr << "Warning: Inconsistent t values for x and y!" << std::endl;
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
  angle_vs_plasma_prop_time = new TH2D("angle_vs_plasma_prop_time", "angle_vs_plasma_prop_time", 100, 0, 4, 100, 50000, 100000);
  y_pos_general = new TH1D("y_pos_general", "y_pos_general", 100, -200, 200);
  y_pos_1track = new TH1D("y_pos_1track", "y_pos_1track", 100, -200, 200);
  y_pos_1track_energy_cut = new TH1D("y_pos_1track_energy_cut", "y_pos_1track_energy_cut", 100, 0, 5);
  energy_general = new TH1D("energy_general", "energy_general", 100, 0, 6);
  energy_1track = new TH1D("energy_1track", "energy_1track", 100, 0, 6);
  z_rec_z_track = new TH1D("z_rec_z_track", "z_rec_z_track", 100, -25, 25);
  plasma_prop_time = new TH1D("plasma_prop_time", "plasma_prop_time", 100, -50, 50);
  plasma_prop_time_vs_z = new TH2D("plasma_prop_time_vs_z", "Plasma Propagation Time vs Z", 100, -200, 200, 100, 50000, 100000);
  z_z_corrected = new TH1D("z_z_corrected", "z_z_corrected", 100, -20, 20);
  z_rec_z_track_corrected = new TH1D("z_rec_z_track_corrected", "z_rec_z_track_corrected", 100, -25, 25);

    // Initialize the vector of histograms
    zrec_ztrack_cell.reserve(100); // Reserve space for 20 histograms
    angle_vs_plasma_prop_time_cell.reserve(100);
    // Define the number of histograms to create


const int numHistograms = 100;
    // Initialize histograms in a separate loop
    for (int i = 0; i < numHistograms; ++i) {
        // Create a unique name and title for each histogram
        std::string name = "cell_" + std::to_string(i);
        std::string title = "cell_ " + std::to_string(i);

        // Initialize the histogram (e.g., 100 bins, range 0 to 100)
        TH1* hist = new TH1D(name.c_str(), title.c_str(), 100, 0, 100);

        // Add the histogram to the vector
        zrec_ztrack_cell.push_back(hist);
    }



    // Initialize histograms in a separate loop
    for (int i = 0; i < numHistograms; ++i) {
        // Create a unique name and title for each histogram
        std::string name2 = "angle_" + std::to_string(i);
        std::string title2 = "angle_ " + std::to_string(i);

        // Initialize the histogram (e.g., 100 bins, range 0 to 100)
        TH2D* hist = new TH2D(name2.c_str(), title2.c_str(), 100, 0, 4, 100, 50000, 100000);

        // Add the histogram to the vector
        angle_vs_plasma_prop_time_cell.push_back(hist);
    }



  
}


falaise_skeleton_module_ptd::~falaise_skeleton_module_ptd()
{
  std::cout<<"saving histograms"<<std::endl;

  save_file->cd();
  angle_vs_plasma_prop_time->Write();
  y_pos_general->Write();
  y_pos_1track->Write();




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

  if (!event.has("PTD")) {
       event_number++;
    return dpp::base_module::PROCESS_SUCCESS;
  }


//////////////////////////////////////////////////////////////////
/////////////////GET CD and pCD VARIABLES/////////////////////////
/////////////////////////////////////////////////////////////////
//////calo varialbes//////



  event_number++;
  return dpp::base_module::PROCESS_SUCCESS;
}

// Implement check_omnums, are_vertex_positions_valid, and sort_vectors_by_time...









//const snemo::datamodel::tracker_trajectory &trajectory = track.get_trajectory();

    //            ptdparticle->set_track_length(trajectory.get_pattern().get_shape().get_length()





