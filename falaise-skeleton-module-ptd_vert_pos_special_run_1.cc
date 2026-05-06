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

  TH2D* time_vs_z;

  //Individual Cell Hists
  std::vector<TH1D*> z_hits_1track_low_angle_ptd_hist_per_cell;
  std::vector<TH1D*> zrec_ztrack_cell;
  std::vector<TH2D*> angle_vs_plasma_prop_time_cell;

  std::vector<TH2D*> time_vs_z_per_cell;
  std::vector<TH2D*> time_vs_z_full_per_cell;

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

  //CD BANK PLOTS
  calo_energy_all_cd = new TH1D("calo_energy_all_cd", "calo_energy_all_cd", 100, 0, 6);
  z_hits_cd_hist = new TH1D("z_hits_cd_hist", "z_hits_cd_hist", 500, -200, 200);

  //PTD BANK PLOTS
  //calo
  calo_energy_1track_ptd = new TH1D("calo_energy_1track_ptd", "calo_energy_1track_ptd", 100, 0, 6);
  //track
  hist_1d_verex_z_ptd = new TH1D("hist_1d_verex_z_ptd", "hist_1d_verex_z_ptd", 500, -200, 200);
  hist_2d_vertex_positions_ptd = new TH2D("hist_2d_vertex_positions_ptd", "hist_2d_vertex_positions_ptd", 50, -300, 300, 50, -200, 200);
  plasma_prop_time = new TH1D("plasma_prop_time", "plasma_prop_time", 100, -50, 50);
  plasma_prop_time_vs_z = new TH2D("plasma_prop_time_vs_z", "Plasma Propagation Time vs Z", 500, -200, 200, 100, 50000, 100000);
  z_hits_1track_ptd_hist = new TH1D("z_hits_1track_ptd_hist", "z_hits_1track_ptd_hist", 500, -200, 200);
  z_hits_1track_low_angle_ptd_hist = new TH1D("z_hits_1track_low_angle_ptd_hist", "z_hits_1track_low_angle_ptd_hist", 500, -200, 200);
  z_hits_1track_ptd_hist_energy_cut = new TH1D("z_hits_1track_ptd_hist_energy_cut", "z_hits_1track_ptd_hist_energy_cut", 100, 0, 5);
  z_rec_z_track = new TH1D("z_rec_z_track", "z_rec_z_track", 100, -25, 25);
  z_z_corrected = new TH1D("z_z_corrected", "z_z_corrected", 100, -20, 20);
  z_rec_z_track_corrected = new TH1D("z_rec_z_track_corrected", "z_rec_z_track_corrected", 100, -25, 25);
  angle_vs_plasma_prop_time = new TH2D("angle_vs_plasma_prop_time", "angle_vs_plasma_prop_time", 100, 0, 4, 100, 50000, 100000);
  time_vs_z = new TH2D("time_vs_z", "time_vs_z", 1000, 0, 520402, 1000, -200, 200);

    // Initialize the vector of histograms
    zrec_ztrack_cell.reserve(100); // Reserve space for 20 histograms
    angle_vs_plasma_prop_time_cell.reserve(100);
    z_hits_1track_low_angle_ptd_hist_per_cell.reserve(100);
    time_vs_z_per_cell.reserve(2035);
    time_vs_z_full_per_cell.reserve(2035);
    // Define the number of histograms to create


const int numHistograms = 100;
    // Initialize histograms in a separate loop
    for (int i = 0; i < numHistograms; ++i) {
        // Create a unique name and title for each histogram
        std::string name = "cell_" + std::to_string(i);
        std::string title = "cell_ " + std::to_string(i);

        // Initialize the histogram (e.g., 100 bins, range 0 to 100)
        TH1D* hist = new TH1D(name.c_str(), title.c_str(), 100, 0, 100);

        // Add the histogram to the vector
        zrec_ztrack_cell.push_back(hist);
    }



    // Initialize histograms in a separate loop
    for (int i = 0; i < numHistograms; ++i) {
        // Create a unique name and title for each histogram
        std::string name2 = "angle_" + std::to_string(i);
        std::string title2 = "angle_ " + std::to_string(i);

        // Initialize the histogram (e.g., 100 bins, range 0 to 100)
        TH2D* hist = new TH2D(name2.c_str(), title2.c_str(), 10, 0, 4, 10, 50000, 100000);

        // Add the histogram to the vector
        angle_vs_plasma_prop_time_cell.push_back(hist);
    }

      for (int i = 0; i < numHistograms; ++i) {
        // Create a unique name and title for each histogram
        std::string name2 = "z_low_angle" + std::to_string(i);
        std::string title2 = "z_low_angle " + std::to_string(i);

        // Initialize the histogram (e.g., 100 bins, range 0 to 100)
        TH1D* hist_z_lowangle = new TH1D(name2.c_str(), title2.c_str() , 500, -200, 200);

        // Add the histogram to the vector
        z_hits_1track_low_angle_ptd_hist_per_cell.push_back(hist_z_lowangle);
       
    }


    for (int i = 0; i < 2034; ++i) {
        // Create a unique name and title for each histogram
        std::string name2 = "time_vs_z_cell" + std::to_string(i);
        std::string title2 = "time_vs_z_cell " + std::to_string(i);

        // Initialize the histogram (e.g., 100 bins, range 0 to 100)
        TH2D* time_vs_z_cell = new TH2D(name2.c_str(), title2.c_str() , 200, 0, 350402, 1500, -150, 150);

        // Add the histogram to the vector
        time_vs_z_per_cell.push_back(time_vs_z_cell);
       
    }


    for (int i = 0; i < 2034; ++i) {
        // Create a unique name and title for each histogram
        std::string name2 = "time_vs_z_cell_full" + std::to_string(i);
        std::string title2 = "time_vs_z_cell_full " + std::to_string(i);

        // Initialize the histogram (e.g., 100 bins, range 0 to 100)
        TH2D* time_vs_z_cell_full = new TH2D(name2.c_str(), title2.c_str() , 200, 0, 350402, 1500, -150, 150);

        // Add the histogram to the vector
        time_vs_z_full_per_cell.push_back(time_vs_z_cell_full);
       
    }



  
}


falaise_skeleton_module_ptd::~falaise_skeleton_module_ptd()
{
  std::cout<<"saving histograms"<<std::endl;

  save_file->cd();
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
  time_vs_z->Write();

  for (auto hist : time_vs_z_full_per_cell) {
        hist->Write(); // Write each histogram to the file
  }

  for (auto hist : time_vs_z_per_cell) {
        hist->Write(); // Write each histogram to the file
  }

  for (auto hist : z_hits_1track_low_angle_ptd_hist_per_cell) {
        hist->Write(); // Write each histogram to the file
  }

  for (auto hist : zrec_ztrack_cell) {
        hist->Write(); // Write each histogram to the file
  }

  for (auto hist : angle_vs_plasma_prop_time_cell) {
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

// const auto & eh = event.get<snemo::datamodel::event_header>("EH");

// int64_t start_time=0;
// int64_t current_time=0;
// int64_t ts_seconds=0;
// std::cout<<"Event number: "<<event_number<<std::endl;
// if (event_number==0){
// if (eh.has_timestamp()) { // Assuming `has_timestamp()` checks if a timestamp exists
//     const auto & timestamp = eh.get_timestamp();
//     ts_seconds = timestamp.get_seconds();
//     std::cout << timestamp << std::endl;
// } else {
//     std::cerr << "Timestamp does not exist." << std::endl;
// }
// const int run_number = eh.get_id().get_run_number();
// start_time = ts_seconds;
// std::cout<<"Run number: "<<run_number<<std::endl;
// std::cout<<"Start time: "<<ts_seconds<<std::endl;
// }
// else{
// const auto & timestamp = eh.get_timestamp();
// int64_t ts_seconds = timestamp.get_seconds();
// int64_t ts_nanoseconds = timestamp.get_nanoseconds();
// double full_time_seconds = ts_seconds + (ts_nanoseconds * 1e-12);
// current_time = full_time_seconds - start_time;
// std::cout<<ts_seconds<<std::endl;
// }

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
  //const snemo::datamodel::unified_digitized_data & UDD = event.get<snemo::datamodel::unified_digitized_data>("UDD");

  std::vector<double> energy_vec;
  std::vector<double> time_vec;
  vector<int>  particle_type;
  vector<double> track_length_vec;
  vector<double> vertex_posx_vec;
  vector<double> vertex_posy_vec;
  vector<double> vertex_posz_vec;
  vector<geomtools::vector_3d> first_direction_vec;
  

  vector<double> hit_vec;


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
  //check tracker hit has bot cathode timestamp
  if (pcd_tracker_hit->has_bottom_cathode_drift_time()){
  double z_hit_cd = tracker_hit_cd->get_z() / CLHEP::cm;
  //Fill hist with Z value
  z_hits_cd_hist->Fill(z_hit_cd);
}}}

//////////////////////////////////////////////////////////////////
/////////////////GET PTD VARIABLES/////////////////////////
/////////////////////////////////////////////////////////////////

for (const datatools::handle<snemo::datamodel::particle_track> & particle : PTD.particles()) {
  //check if only have one track in the event
  //if (PTD.particles().size()==1){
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
  //CALO INFO FROM PTD
  for (const auto & calo_hit : calorimeter_hits){
  const double calo_energy_PTD = calo_hit->get_energy() / CLHEP::MeV; 
  calo_energy_1track_ptd->Fill(calo_energy_PTD);}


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
  //std::cout<<"vertex pos: "<<source_x<<"   "<<source_y<<"   "<<source_z<<std::endl;
}
  //VERT POS INFO FROM PTD
  const auto& tracker_hits_ptd = trajectory.get_cluster().hits();
  //LOOP OVER TRACKER HITS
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

       const geomtools::geom_id & tracker_id_PTD = tracker_hit_ptd->get_geom_id();
      int tracker_id = snemo::datamodel::gg_num(tracker_id_PTD);

      if (angle<1.7453 && angle>1.3962){
        z_hits_1track_low_angle_ptd_hist->Fill(z_hit_ptd);
        time_vs_z->Fill(event_number,z_hit_ptd);
        time_vs_z_per_cell[(tracker_id)]->Fill(event_number,z_hit_ptd);
        if ((tracker_id)<100){
        z_hits_1track_low_angle_ptd_hist_per_cell[(tracker_id)]->Fill(z_hit_ptd);}
      }

      time_vs_z_full_per_cell[(tracker_id)]->Fill(event_number,z_hit_ptd);

      //time_vs_z_full->Fill(event_number,z_hit_ptd);

      double bot_ts = pcd_tracker_hit->get_bottom_cathode_drift_time();
      double top_ts = pcd_tracker_hit->get_top_cathode_drift_time();

      //manually calculate z value from timestamps
      double z_man = 2.945*100*0.5*(bot_ts-top_ts)*pow((top_ts+bot_ts),-1);

      //calculate corrected z using k
      double z_corrected_term = (bot_ts-top_ts)*pow((top_ts+bot_ts),-1);
      double leff = 2.945*100;
      double k = 0.015*0.01;
      double z_corrected = leff*0.5*z_corrected_term - k*pow(leff,2)*0.25*z_corrected_term*(1-abs(z_corrected_term));

      //find corresponding value of z to track passing through the cell
      double z_track = calculate_z(tracker_hit_ptd->get_x(),tracker_hit_ptd->get_y(),first_direction.x(),first_direction.y(),first_direction.z(),last_point.x(),last_point.y(),last_point.z());

      //print different z values
      //std::cout<<"z track: "<<z_track<<"     z_ptd: "<<z_hit_ptd<<"   z_man: "<<z_man<<std::endl;
      //fill hist for z_ptd to z_track
      z_rec_z_track->Fill(z_hit_ptd-z_track);
      //get tracker cell ID
      //fill individual hists for first 100 cells
      if ((tracker_id)<100){
      zrec_ztrack_cell[(tracker_id)]->Fill(z_hit_ptd-z_track);}
      //fill plasma prop hists
      plasma_prop_time->Fill((bot_ts+top_ts));
      plasma_prop_time_vs_z->Fill(z_hit_ptd,(bot_ts+top_ts));
      //cout plasma prop time
      //std::cout<<bot_ts+top_ts<<std::endl;
      //fill z comparison plots
      z_z_corrected->Fill(z_hit_ptd-z_corrected);
      z_rec_z_track_corrected->Fill(z_corrected-z_track);
      //calculate angle of track to the normal
      //print angle
      //std::cout<<"angle: "<<angle<<std::endl;
      //fill hist

      angle_vs_plasma_prop_time->Fill(angle,bot_ts+top_ts);
      //fill individual plots for first 100 cells
      if ((tracker_id)<100){
      angle_vs_plasma_prop_time_cell[(tracker_id)]->Fill(angle,bot_ts+top_ts);

  }}}}}//}

  event_number++;
  return dpp::base_module::PROCESS_SUCCESS;
}

// Implement check_omnums, are_vertex_positions_valid, and sort_vectors_by_time...









//const snemo::datamodel::tracker_trajectory &trajectory = track.get_trajectory();

    //            ptdparticle->set_track_length(trajectory.get_pattern().get_shape().get_length()





