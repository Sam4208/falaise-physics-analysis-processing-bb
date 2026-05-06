#include <bayeux/dpp/chain_module.h>
#include <falaise/snemo/datamodels/calibrated_data.h>
#include <falaise/snemo/datamodels/particle_track_data.h>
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
#include <TGraph.h>
#include <vector>
#include <algorithm>
#include <cstddef>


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
  

  TH1D* calo1_track0;

  TH1D* calo1_track1;

  TH1D* calo2_track0_time0;
  TH1D* calo2_track0_time1;

  TH1D* calo2_track1_first_time0;
  TH1D* calo2_track1_first_time1;
  TH1D* calo2_track1_last_time0;
  TH1D* calo2_track1_last_time1;

  TH1D* calo2_track2_time0;
  TH1D* calo2_track2_time1;

  TH1D* calo3_track0_time0;
  TH1D* calo3_track0_time1;
  TH1D* calo3_track0_time2;

  TH1D* calo3_track1_first_time0;
  TH1D* calo3_track1_first_time1;
  TH1D* calo3_track1_first_time2;
  TH1D* calo3_track1_middle_time0;
  TH1D* calo3_track1_middle_time1;
  TH1D* calo3_track1_middle_time2;
  TH1D* calo3_track1_last_time0;
  TH1D* calo3_track1_last_time1;
  TH1D* calo3_track1_last_time2;

  TH1D* calo3_track2_calo_first_time0;
  TH1D* calo3_track2_calo_first_time1;
  TH1D* calo3_track2_calo_first_time2;
  TH1D* calo3_track2_calo_middle_time0;
  TH1D* calo3_track2_calo_middle_time1;
  TH1D* calo3_track2_calo_middle_time2;
  TH1D* calo3_track2_calo_last_time0;
  TH1D* calo3_track2_calo_last_time1;
  TH1D* calo3_track2_calo_last_time2;

  TH1D* calo3_track3_time0;
  TH1D* calo3_track3_time1;
  TH1D* calo3_track3_time2;


  TH1D* number_of_tracks_per_event;
  TH1D* number_of_calo_hits_per_event;

  TH2D* tracks_vs_calo_hits_per_event;






  TH1D* calo_gamma_tag_7_hist;
  TH1D* calo_gamma_tag_5_hist;


  TH2D* source_foil_verticies_hist;
  TH1D* time_hist;
  TH1D* time_hist2;
  TH2D* gamma_tag_energy_2d_hist;
  TH1D* gamma_tag_energy_hist;
  TH1D* gamma_tag_energy_hist_select_7;
  TH1D* gamma_tag_energy_hist_select_5;
  TH1D* candidate_energy_hist;
  TH2D* energy_vs_speed_hist;
  TH2D* energy_vs_speed_last_hit_hist;
  TH2D* mass_hist;
  TGraph* graph_average;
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
  log_file.open("output_events.txt");







  calo1_track0 = new TH1D("calo1_track0", "calo1_track0", 100, 0, 5);
  calo1_track1 = new TH1D("calo1_track1", "calo1_track1", 100, 0, 5);

  calo2_track0_time0 = new TH1D("calo2_track0_time0", "calo2_track0_time0", 100, 0, 5);
  calo2_track0_time1 = new TH1D("calo2_track0_time1", "calo2_track0_time1", 100, 0, 5);

  calo2_track1_first_time0 = new TH1D("calo2_track1_first_time0", "calo2_track1_first_time0", 100, 0, 5);
  calo2_track1_first_time1 = new TH1D("calo2_track1_first_time1", "calo2_track1_first_time1", 100, 0, 5);
  calo2_track1_last_time0 = new TH1D("calo2_track1_last_time0", "calo2_track1_last_time0", 100, 0, 5);
  calo2_track1_last_time1 = new TH1D("calo2_track1_last_time1", "calo2_track1_last_time1", 100, 0, 5);

  calo2_track2_time0 = new TH1D("calo2_track2_time0", "calo2_track2_time0", 100, 0, 5);
  calo2_track2_time1 = new TH1D("calo2_track2_time1", "calo2_track2_time1", 100, 0, 5);

  calo3_track0_time0 = new TH1D("calo3_track0_time0", "calo3_track0_time0", 100, 0, 5);
  calo3_track0_time1 = new TH1D("calo3_track0_time1", "calo3_track0_time1", 100, 0, 5);
  calo3_track0_time2 = new TH1D("calo3_track0_time2", "calo3_track0_time2", 100, 0, 5);

  calo3_track1_first_time0 = new TH1D("calo3_track1_first_time0", "calo3_track1_first_time0", 100, 0, 5);
  calo3_track1_first_time1 = new TH1D("calo3_track1_first_time1", "calo3_track1_first_time1", 100, 0, 5);
  calo3_track1_first_time2 = new TH1D("calo3_track1_first_time2", "calo3_track1_first_time2", 100, 0, 5);
  calo3_track1_middle_time0 = new TH1D("calo3_track1_middle_time0", "calo3_track1_middle_time0", 100, 0, 5);
  calo3_track1_middle_time1 = new TH1D("calo3_track1_middle_time1", "calo3_track1_middle_time1", 100, 0, 5);
  calo3_track1_middle_time2 = new TH1D("calo3_track1_middle_time2", "calo3_track1_middle_time2", 100, 0, 5);
  calo3_track1_last_time0 = new TH1D("calo3_track1_last_time0", "calo3_track1_last_time0", 100, 0, 5);
  calo3_track1_last_time1 = new TH1D("calo3_track1_last_time1", "calo3_track1_last_time1", 100, 0, 5);
  calo3_track1_last_time2 = new TH1D("calo3_track1_last_time2", "calo3_track1_last_time2", 100, 0, 5);

  calo3_track2_calo_first_time0 = new TH1D("calo3_track2_calo_first_time0", "calo3_track2_calo_first_time0", 100, 0, 5);
  calo3_track2_calo_first_time1 = new TH1D("calo3_track2_calo_first_time1", "calo3_track2_calo_first_time1", 100, 0, 5);
  calo3_track2_calo_first_time2 = new TH1D("calo3_track2_calo_first_time2", "calo3_track2_calo_first_time2", 100, 0, 5);
  calo3_track2_calo_middle_time0 = new TH1D("calo3_track2_calo_middle_time0", "calo3_track2_calo_middle_time0", 100, 0, 5);
  calo3_track2_calo_middle_time1 = new TH1D("calo3_track2_calo_middle_time1", "calo3_track2_calo_middle_time1", 100, 0, 5);
  calo3_track2_calo_middle_time2 = new TH1D("calo3_track2_calo_middle_time2", "calo3_track2_calo_middle_time2", 100, 0, 5);
  calo3_track2_calo_last_time0 = new TH1D("calo3_track2_calo_last_time0", "calo3_track2_calo_last_time0", 100, 0, 5);
  calo3_track2_calo_last_time1 = new TH1D("calo3_track2_calo_last_time1", "calo3_track2_calo_last_time1", 100, 0, 5);
  calo3_track2_calo_last_time2 = new TH1D("calo3_track2_calo_last_time2", "calo3_track2_calo_last_time2", 100, 0, 5);

  calo3_track3_time0 = new TH1D("calo3_track3_time0", "calo3_track3_time0", 100, 0, 5);
  calo3_track3_time1 = new TH1D("calo3_track3_time1", "calo3_track3_time1", 100, 0, 5);
  calo3_track3_time2 = new TH1D("calo3_track3_time2", "calo3_track3_time2", 100, 0, 5);


  number_of_tracks_per_event = new TH1D("number_of_tracks_per_event", "number_of_tracks_per_event", 10, 0, 10);
  number_of_calo_hits_per_event = new TH1D("number_of_calo_hits_per_event", "number_of_calo_hits_per_event", 20, 0, 20);

  tracks_vs_calo_hits_per_event = new TH2D("tracks_vs_calo_hits_per_event", "tracks_vs_calo_hits_per_event", 10, 0, 10, 20, 0, 20);












  save_file = new TFile("analysis_output.root", "RECREATE");
  time_hist = new TH1D("time_hist", "time_hist", 100, -30, 30);
  time_hist2 = new TH1D("time_hist2", "time_hist2", 100, -30, 30);
  gamma_tag_energy_2d_hist = new TH2D("gamma_tag_energy_2d_hist", "gamma_tag_energy_2d_hist", 100,0,10,100, -10, 10);
  gamma_tag_energy_hist = new TH1D("gamma_tag_energy_hist", "gamma_tag_energy_hist", 100, 0, 10);
  gamma_tag_energy_hist_select_5 = new TH1D("gamma_tag_energy_hist_select_5", "gamma_tag_energy_hist_select_5", 100, 0, 10);
  gamma_tag_energy_hist_select_7 = new TH1D("gamma_tag_energy_hist_select_7", "gamma_tag_energy_hist_select_7", 100, 0, 10);
  candidate_energy_hist = new TH1D("candidate_energy_hist", "candidate_energy_hist", 100, 0, 10);
  energy_vs_speed_hist = new TH2D("energy_vs_speed_hist", "energy_vs_speed_hist", 100,0,400,100, 0, 5);
  energy_vs_speed_last_hit_hist = new TH2D("energy_vs_speed_last_hit_hist", "energy_vs_speed_last_hit_hist", 100,0,400,100, 0, 5);
  source_foil_verticies_hist = new TH2D("source_foil_verticies_hist", "source_foil_verticies_hist", 100,-3000,3000,100, -2000, 2000);
  mass_hist = new TH2D("mass_hist", "mass_hist", 100,0,3,100, 0, 5);
}


falaise_skeleton_module_ptd::~falaise_skeleton_module_ptd()
{
  std::cout<<"saving histograms"<<std::endl;
  plot_x_bin_averages(graph_average, mass_hist);

  save_file->cd();

  calo1_track0->Write();
  calo1_track1->Write();
  calo2_track0_time0->Write();
  calo2_track0_time1->Write();
  calo2_track1_first_time0->Write();
  calo2_track1_first_time1->Write();
  calo2_track1_last_time0->Write();
  calo2_track1_last_time1->Write();
  calo2_track2_time0->Write();
  calo2_track2_time1->Write();
  calo3_track0_time0->Write();
  calo3_track0_time1->Write();
  calo3_track0_time2->Write();
  calo3_track1_last_time0->Write();
  calo3_track1_last_time1->Write();
  calo3_track1_last_time2->Write();
  calo3_track1_middle_time0->Write();
  calo3_track1_middle_time1->Write();
  calo3_track1_middle_time2->Write();
  calo3_track2_calo_first_time0->Write();
  calo3_track2_calo_first_time1->Write();
  calo3_track2_calo_first_time2->Write();
  calo3_track2_calo_middle_time0->Write();
  calo3_track2_calo_middle_time1->Write();
  calo3_track2_calo_middle_time2->Write();
  calo3_track2_calo_last_time0->Write();
  calo3_track2_calo_last_time1->Write();
  calo3_track2_calo_last_time2->Write();
  calo3_track3_time0->Write();
  calo3_track3_time1->Write();
  calo3_track3_time2->Write();
  number_of_tracks_per_event->Write();
  number_of_calo_hits_per_event->Write();
  tracks_vs_calo_hits_per_event->Write();

  graph_average->Write();
  energy_vs_speed_hist->Write();
  energy_vs_speed_last_hit_hist->Write();
  time_hist->Write();
  time_hist2->Write("time with vertex cut");
  candidate_energy_hist->Write();
  source_foil_verticies_hist->Write();
  mass_hist->Write();
  save_file->Write();
  save_file->Close();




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
  log_file << "Processing event: " << event_number << endl;

  if (!event.has("PTD")) {
    log_file << "No PTD bank found in event " << event_number << endl;
    event_number++;
    return dpp::base_module::PROCESS_SUCCESS;
  }

  const snemo::datamodel::particle_track_data & PTD = event.get<snemo::datamodel::particle_track_data>("PTD");
  std::vector<double> energy_vec;
  std::vector<double> time_vec;
  vector<int>  particle_type;
  vector<double> track_length_vec;
  vector<double> vertex_posx_vec;
  vector<double> vertex_posy_vec;
  vector<double> vertex_posz_vec;
  vector<geomtools::vector_3d> first_direction_vec;

  for (const datatools::handle<snemo::datamodel::particle_track> & particle : PTD.particles()) {
    const auto& calorimeter_hits = particle->get_associated_calorimeter_hits();
    const snemo::datamodel::tracker_trajectory &trajectory = particle->get_trajectory();
    const auto& track_length = trajectory.get_pattern().get_shape().get_length();
    geomtools::vector_3d first_direction = trajectory.get_pattern().get_first_direction();
    
    const std::vector<datatools::handle<snemo::datamodel::vertex>> &particle_vertices = particle->get_vertices();
    double source_x=-1;
    double source_y=-1;
    double source_z=-1;
    
    for (datatools::handle<snemo::datamodel::vertex> iVertex : particle_vertices) {
      snemo::datamodel::vertex vtx = iVertex.get();
      
      if (vtx.is_on_source_foil()) {
        source_x =  vtx.get_spot().get_position().x();
        source_y =  vtx.get_spot().get_position().y();
        source_z =  vtx.get_spot().get_position().z();
      }
    }

    if (!calorimeter_hits.empty()) {
      double energy = calorimeter_hits[0]->get_energy() / CLHEP::MeV; 
      double time = calorimeter_hits[0]->get_time() / CLHEP::ns;

      bool unique = true;
      for (size_t i = 0; i < energy_vec.size(); ++i) {
        if (energy_vec.at(i) == energy) {
          unique = false;
        }
      }
      
      if (unique) {
        energy_vec.push_back(energy);
        time_vec.push_back(time);
        track_length_vec.push_back(track_length);
        vertex_posx_vec.push_back(source_x);
        vertex_posy_vec.push_back(source_y);
        vertex_posz_vec.push_back(source_z);
        first_direction_vec.push_back(first_direction);
      }
    }
  }

  std::vector<double> energy_vec_full;
  std::vector<double> time_vec_full;
  std::vector<std::array<int, 4>> SWCR_vector;

  if (!event.has("CD")) {
    log_file << "No CD bank found in event " << event_number << endl;
    return dpp::base_module::PROCESS_SUCCESS;
  }

  const snemo::datamodel::calibrated_data & CD = event.get<snemo::datamodel::calibrated_data>("CD");

  for (const auto & calo_hit : CD.calorimeter_hits()) {
    const geomtools::geom_id & calo_geom_id = calo_hit->get_geom_id();
    std::array<int, 4> SWCR = {-1, -1, -1, -1};

    switch (calo_hit->get_geom_id().get_type()) {
      case 1302:
        SWCR[0] = calo_hit->get_geom_id().get(1);
        SWCR[2] = calo_hit->get_geom_id().get(2);
        SWCR[3] = calo_hit->get_geom_id().get(3);
        break;
      case 1232:
        SWCR[0] = calo_hit->get_geom_id().get(1);
        SWCR[1] = calo_hit->get_geom_id().get(2);
        SWCR[2] = calo_hit->get_geom_id().get(3);
        SWCR[3] = calo_hit->get_geom_id().get(4);
        break;
      case 1252:
        SWCR[0] = calo_hit->get_geom_id().get(1);
        SWCR[1] = calo_hit->get_geom_id().get(2);
        SWCR[2] = calo_hit->get_geom_id().get(3);
        break;
    }

    const double calo_time_ns = calo_hit->get_time() / CLHEP::ns;
    const double calo_energy_mev = calo_hit->get_energy() / CLHEP::MeV;

    bool unique = true;
    for (size_t i = 0; i < energy_vec_full.size(); ++i) {
      if (energy_vec_full.at(i) == calo_energy_mev) {
        unique = false;
      }
    }

    if (unique) {
      energy_vec_full.push_back(calo_energy_mev);
      time_vec_full.push_back(calo_time_ns);
      SWCR_vector.push_back(SWCR);
    }
  }

  std::vector<double> gamma_tag_energy;
  std::vector<double> gamma_tag_time;

  if (check_omnums(SWCR_vector)) {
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
      }
    }

    sort_vectors_by_time(gamma_tag_time, gamma_tag_energy);
    sort_vectors_by_time(time_vec, energy_vec);

    if (gamma_tag_energy.size() == 1 && energy_vec.size() == 0) {
      calo1_track0->Fill(gamma_tag_energy.at(0));
    }
    if (gamma_tag_energy.size() == 0 && energy_vec.size() == 1) {
      calo1_track1->Fill(energy_vec.at(0));
    }
    if (gamma_tag_energy.size() == 2 && energy_vec.size() == 0) {
      calo2_track0_time0->Fill(gamma_tag_energy.at(0));
      calo2_track0_time1->Fill(gamma_tag_energy.at(1));
    }
    if (gamma_tag_energy.size() == 1 && energy_vec.size() == 1) {
      if (time_vec.at(0) < gamma_tag_time.at(0)) {
        calo2_track1_first_time0->Fill(energy_vec.at(0));
        calo2_track1_first_time1->Fill(gamma_tag_energy.at(0));
      } else {
        calo2_track1_last_time0->Fill(gamma_tag_energy.at(0));
        calo2_track1_last_time1->Fill(energy_vec.at(0));
      }
    }
    if (gamma_tag_energy.size() == 0 && energy_vec.size() == 2) {
      calo2_track2_time0->Fill(energy_vec.at(0));
      calo2_track2_time1->Fill(energy_vec.at(1));
    }
    if (gamma_tag_energy.size() == 3 && energy_vec.size() == 0) {
      calo3_track0_time0->Fill(gamma_tag_energy.at(0));
      calo3_track0_time1->Fill(gamma_tag_energy.at(1));
      calo3_track0_time2->Fill(gamma_tag_energy.at(2));
    }
    if (gamma_tag_energy.size() == 2 && energy_vec.size() == 1) {
      if (time_vec.at(0) < gamma_tag_time.at(0)) {
        calo3_track1_first_time0->Fill(energy_vec.at(0));
        calo3_track1_first_time1->Fill(gamma_tag_energy.at(0));
        calo3_track1_first_time2->Fill(gamma_tag_energy.at(1));
      }
      if (time_vec.at(0) > gamma_tag_time.at(0) && time_vec.at(0) < gamma_tag_time.at(1)) {
        calo3_track1_middle_time0->Fill(gamma_tag_energy.at(0));
        calo3_track1_middle_time1->Fill(energy_vec.at(0));
        calo3_track1_middle_time2->Fill(gamma_tag_energy.at(1));
      }
      if (time_vec.at(0) > gamma_tag_time.at(1)) {
        calo3_track1_last_time0->Fill(gamma_tag_energy.at(0));
        calo3_track1_last_time1->Fill(gamma_tag_energy.at(1));
        calo3_track1_last_time2->Fill(energy_vec.at(0));
      }
    }
    if (gamma_tag_energy.size() == 1 && energy_vec.size() == 2) {
      if (gamma_tag_time.at(0) < time_vec.at(0)) {
        calo3_track2_calo_first_time0->Fill(gamma_tag_energy.at(0));
        calo3_track2_calo_first_time1->Fill(energy_vec.at(0));
        calo3_track2_calo_first_time2->Fill(energy_vec.at(1));
      }
      if (gamma_tag_time.at(0) > time_vec.at(0) && gamma_tag_time.at(0) < time_vec.at(1)) {
        calo3_track2_calo_middle_time0->Fill(energy_vec.at(0));
        calo3_track2_calo_middle_time1->Fill(gamma_tag_energy.at(0));
        calo3_track2_calo_middle_time2->Fill(energy_vec.at(1));
      }
      if (gamma_tag_time.at(0) > time_vec.at(1)) {
        calo3_track2_calo_last_time0->Fill(energy_vec.at(0));
        calo3_track2_calo_last_time1->Fill(energy_vec.at(1));
        calo3_track2_calo_last_time2->Fill(gamma_tag_energy.at(0));
      }
    }
    if (gamma_tag_energy.size() == 0 && energy_vec.size() == 3) {
      calo3_track3_time0->Fill(energy_vec.at(0));
      calo3_track3_time1->Fill(energy_vec.at(1));
      calo3_track3_time2->Fill(energy_vec.at(2));
    }

    number_of_tracks_per_event->Fill(energy_vec.size());
    number_of_calo_hits_per_event->Fill(gamma_tag_energy.size());
    tracks_vs_calo_hits_per_event->Fill(energy_vec.size(), gamma_tag_energy.size());

    if (energy_vec_full.size() == 2 && energy_vec.size() == 2) {
      time_hist->Fill(time_vec.at(0) - time_vec.at(1));
      bool tag_0_positron = false;
      bool tag_1_positron = false;
      int gamma_tag_index = -1;

      if (are_vertex_positions_valid(vertex_posx_vec, vertex_posy_vec, vertex_posz_vec)) {
        if (abs(vertex_posx_vec.at(0) - vertex_posx_vec.at(1)) < 15) {
          if (abs(vertex_posy_vec.at(0) - vertex_posy_vec.at(1)) < 15) {
            if (abs(vertex_posz_vec.at(0) - vertex_posz_vec.at(1)) < 15) {
              source_foil_verticies_hist->Fill(vertex_posy_vec.at(0), vertex_posz_vec.at(0));

              double track_length_total = track_length_vec.at(0) + track_length_vec.at(1);
              double electron_speed = abs(track_length_total * pow(time_vec.at(0) - time_vec.at(1), -1));

              time_hist2->Fill(time_vec.at(0) - time_vec.at(1));
              energy_vs_speed_hist->Fill(electron_speed, energy_vec.at(0) + energy_vec.at(1));
              double c = 300;
              double relativ_term = electron_speed * pow(c, -1) * pow((1 - pow(electron_speed, 2) * pow(c, -2)), -0.5);

              if (time_vec.at(0) > time_vec.at(1)) {
                energy_vs_speed_last_hit_hist->Fill(electron_speed, energy_vec.at(0));
                mass_hist->Fill(relativ_term, energy_vec.at(0));
              } else {
                energy_vs_speed_last_hit_hist->Fill(electron_speed, energy_vec.at(1));
                mass_hist->Fill(relativ_term, energy_vec.at(1));
              }
            }
          }
        }
      }

      if (abs(time_vec.at(0) - time_vec.at(1)) < 1) {
        candidate_energy_hist->Fill(energy_vec.at(0) + energy_vec.at(1));
        for (size_t i = 0; i < gamma_tag_time.size(); i++) {
          if (i != gamma_tag_index && gamma_tag_time.at(i) < (time_vec.at(0) + time_vec.at(1)) * 0.5) {
            gamma_tag_energy_hist->Fill(gamma_tag_energy.at(i));

            if (energy_vec.at(0) + energy_vec.at(1) > 4.7 && energy_vec.at(0) + energy_vec.at(1) < 5.3) {
              gamma_tag_energy_hist_select_5->Fill(gamma_tag_energy.at(i));
            }
            if (energy_vec.at(0) + energy_vec.at(1) > 6 && energy_vec.at(0) + energy_vec.at(1) < 7) {
              gamma_tag_energy_hist_select_7->Fill(gamma_tag_energy.at(i));
            }
          }
        }
      }
    }
  }

  log_file << "Processed event number: " << event_number << endl;
  event_number++;
  return dpp::base_module::PROCESS_SUCCESS;
}










//const snemo::datamodel::tracker_trajectory &trajectory = track.get_trajectory();

    //            ptdparticle->set_track_length(trajectory.get_pattern().get_shape().get_length()



