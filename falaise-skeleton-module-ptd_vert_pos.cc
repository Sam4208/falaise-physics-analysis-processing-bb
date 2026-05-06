#include <bayeux/dpp/chain_module.h>
#include <falaise/snemo/datamodels/calibrated_data.h>
#include <falaise/snemo/datamodels/particle_track_data.h>
#include <falaise/snemo/datamodels/precalibrated_data.h>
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
#include <sqlite3.h>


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

  sqlite3* db;
  int rc;
  std::string create_events_table_query;
  std::string create_tracks_table_query;
  std::string create_calo_hits_table_query;

  TH1D* calo1_;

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


  rc = sqlite3_open("sq_SN_database.db", &db);
  save_file = new TFile("analysis_output.root", "RECREATE");

// Create the "events", "tracks", and "calo_hits" tables
create_events_table_query =
    "CREATE TABLE IF NOT EXISTS events ("
    "event_number INTEGER PRIMARY KEY);";
rc = sqlite3_exec(db, create_events_table_query.c_str(), nullptr, nullptr, nullptr);

create_tracks_table_query =
    "CREATE TABLE IF NOT EXISTS tracks ("
    "event_number INTEGER, "
    "vertex_position_x REAL, "
    "vertex_position_y REAL, "
    "vertex_position_z REAL, "
    "calo_hit_time REAL, "
    "energy REAL, "
    "om_number INTEGER, "
    "S INTEGER, "
    "W INTEGER, "
    "C INTEGER, "
    "R INTEGER, "
    "Type INTEGER, "
    "FOREIGN KEY(event_number) REFERENCES events(event_number));";
rc = sqlite3_exec(db, create_tracks_table_query.c_str(), nullptr, nullptr, nullptr);

create_calo_hits_table_query =
    "CREATE TABLE IF NOT EXISTS calo_hits ("
    "event_number INTEGER, "
    "energy REAL, "
    "calo_hit_time REAL, "
    "om_number INTEGER, "
    "FOREIGN KEY(event_number) REFERENCES events(event_number));";
rc = sqlite3_exec(db, create_calo_hits_table_query.c_str(), nullptr, nullptr, nullptr);



}


falaise_skeleton_module_ptd::~falaise_skeleton_module_ptd()
{
  std::cout<<"saving histograms"<<std::endl;


  save_file->cd();

  save_file->Close();

  sqlite3_close(db);
  std::cout << "Data successfully stored in the SQLite database." << std::endl;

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



// Insert event into the "events" table
//std::cout << "Inserting event number: " << event_number << std::endl;
std::string insert_event_query =
    "INSERT INTO events (event_number) VALUES (" + std::to_string(event_number) + ");";
rc = sqlite3_exec(db, insert_event_query.c_str(), nullptr, nullptr, nullptr);





  const snemo::datamodel::particle_track_data & PTD = event.get<snemo::datamodel::particle_track_data>("PTD");
  const snemo::datamodel::precalibrated_data & pCD = event.get<snemo::datamodel::precalibrated_data>("pCD");
  std::vector<double> energy_vec;
  std::vector<double> time_vec;
  vector<int>  particle_type;
  vector<double> track_length_vec;
  vector<double> vertex_posx_vec;
  vector<double> vertex_posy_vec;
  vector<double> vertex_posz_vec;
  vector<geomtools::vector_3d> first_direction_vec;
  vector<int> geom_id_sum_vec;

  for (const datatools::handle<snemo::datamodel::particle_track> & particle : PTD.particles()) {
    const auto& calorimeter_hits = particle->get_associated_calorimeter_hits();
    const snemo::datamodel::tracker_trajectory &trajectory = particle->get_trajectory();
    const auto& track_length = trajectory.get_pattern().get_shape().get_length();
    geomtools::vector_3d first_direction = trajectory.get_pattern().get_first_direction();
    
    const auto &particle_vertices = particle->get_vertices();
    double source_x=-1;
    double source_y=-1;
    double source_z=-1;

    std::vector<double> vertex_pos= {-1, -1, -1};
    double energy=-1;
    double time=-1;
    std::array<int, 5> SWCR_type = {-1, -1, -1, -1, -1};
    
    bool tracker_hits_unique=true;

    
    const auto& tracker_hits_ptd = trajectory.get_cluster().hits();
     int geom_id_sum = 0;
     for (const auto & tracker_hit_ptd : tracker_hits_ptd) {
     // std::cout<<tracker_hit_ptd->get_id()<<std::endl;  

if ( tracker_hit_ptd->get_auxiliaries().has_key("pCD.parent") ) {
   const int pCD_index = tracker_hit_ptd->get_auxiliaries().fetch_integer("pCD.parent");
   const auto & pcd_tracker_hit = pCD.tracker_hits().at(pCD_index);
   const auto tracker_geom_id_1 = pcd_tracker_hit->get_geom_id().get(1);
   const auto tracker_geom_id_2 = pcd_tracker_hit->get_geom_id().get(2);
   const auto tracker_geom_id_3 = pcd_tracker_hit->get_geom_id().get(3);

   int tracker_geom_id = tracker_geom_id_1*9*113 + tracker_geom_id_2*9 + tracker_geom_id_3  ;

  // std::cout<<"-------------Tracker hit ID: " << tracker_geom_id_1 <<" "<<tracker_geom_id_2<<" "<<tracker_geom_id_3<< std::endl;
   geom_id_sum+=tracker_geom_id;

}}

if (std::find(geom_id_sum_vec.begin(), geom_id_sum_vec.end(), geom_id_sum) != geom_id_sum_vec.end()){
  tracker_hits_unique=false;
}

geom_id_sum_vec.push_back(geom_id_sum);


    for (datatools::handle<snemo::datamodel::vertex> iVertex : particle_vertices) {
      snemo::datamodel::vertex vtx = iVertex.get();

      if (vtx.is_on_source_foil()) {
        source_x =  vtx.get_spot().get_position().x();
        source_y =  vtx.get_spot().get_position().y();
        source_z =  vtx.get_spot().get_position().z();
        vertex_pos = {source_x, source_y, source_z};

      }
    }

    bool unique = true;
    if (!calorimeter_hits.empty()) {
      energy = calorimeter_hits[0]->get_energy() / CLHEP::MeV; 
      time = calorimeter_hits[0]->get_time() / CLHEP::ns;
      const geomtools::geom_id & calo_geom_id_tracks = calorimeter_hits[0]->get_geom_id();
      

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

        switch (calo_geom_id_tracks.get_type()) {
          case 1302:
            SWCR_type[0] = calo_geom_id_tracks.get(1);
            SWCR_type[2] = calo_geom_id_tracks.get(2);
            SWCR_type[3] = calo_geom_id_tracks.get(3);
            SWCR_type[4] = 1302;
            break;
          case 1232:
            SWCR_type[0] = calo_geom_id_tracks.get(1);
            SWCR_type[1] = calo_geom_id_tracks.get(2);
            SWCR_type[2] = calo_geom_id_tracks.get(3);
            SWCR_type[3] = calo_geom_id_tracks.get(4);
            SWCR_type[4] = 1232;
            break;
          case 1252:
            SWCR_type[0] = calo_geom_id_tracks.get(1);
            SWCR_type[1] = calo_geom_id_tracks.get(2);
            SWCR_type[2] = calo_geom_id_tracks.get(3);
            SWCR_type[4] = 1252;
            break;
        }


    }

// Insert tracks with vertex_position (x, y, z), calo_hit_time, and energy
      int S = SWCR_type[0];
      int W = SWCR_type[1];
      int C = SWCR_type[2];
      int R = SWCR_type[3];
      int Type = SWCR_type[4];

                if (unique && tracker_hits_unique) {
               //   std::cout << "vertex_position: (" << vertex_pos[0] << ", " << vertex_pos[1] << ", " << vertex_pos[2] << "), "
               //             << "calo_hit_time: " << time << ", energy: " << energy << ", "
               //             << "S: " << S << ", W: " << W << ", C: " << C << ", R: " << R << ", Type: " << Type << std::endl;

                  std::string insert_track_query =
                      "INSERT INTO tracks (event_number, vertex_position_x, vertex_position_y, vertex_position_z, calo_hit_time, energy, S, W, C, R, Type) VALUES (" +
                      std::to_string(event_number) + ", " + std::to_string(vertex_pos[0]) + ", " +
                      std::to_string(vertex_pos[1]) + ", " + std::to_string(vertex_pos[2]) + ", " +
                      std::to_string(time) + ", " + std::to_string(energy) + ", " +
                      std::to_string(S) + ", " + std::to_string(W) + ", " + std::to_string(C) + ", " +
                      std::to_string(R) + ", '" + std::to_string(Type) + "');";

                  rc = sqlite3_exec(db, insert_track_query.c_str(), nullptr, nullptr, nullptr); 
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

    switch (calo_geom_id.get_type()) {
      case 1302:
        SWCR[0] = calo_geom_id.get(1);
        SWCR[2] = calo_geom_id.get(2);
        SWCR[3] = calo_geom_id.get(3);
        break;
      case 1232:
        SWCR[0] = calo_geom_id.get(1);
        SWCR[1] = calo_geom_id.get(2);
        SWCR[2] = calo_geom_id.get(3);
        SWCR[3] = calo_geom_id.get(4);
        break;
      case 1252:
        SWCR[0] = calo_geom_id.get(1);
        SWCR[1] = calo_geom_id.get(2);
        SWCR[2] = calo_geom_id.get(3);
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






   // std::cout << "energy: " << calo_energy_mev << ", calo_hit_time: " << calo_time_ns << std::endl;
    std::string insert_calo_hit_query =
        "INSERT INTO calo_hits (event_number, energy, calo_hit_time) VALUES (" +
        std::to_string(event_number) + ", " + std::to_string(calo_energy_mev) + ", " +
        std::to_string(calo_time_ns) + ");";
    rc = sqlite3_exec(db, insert_calo_hit_query.c_str(), nullptr, nullptr, nullptr);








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





















  }

  log_file << "Processed event number: " << event_number << endl;
  event_number++;
  return dpp::base_module::PROCESS_SUCCESS;
}

// Implement check_omnums, are_vertex_positions_valid, and sort_vectors_by_time...









//const snemo::datamodel::tracker_trajectory &trajectory = track.get_trajectory();

    //            ptdparticle->set_track_length(trajectory.get_pattern().get_shape().get_length()





