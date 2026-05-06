#include <bayeux/dpp/chain_module.h>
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
#include <algorithm> // Required for std::find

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

  TFile *save_file;
  TH1* output_hist;
  TH1* output_hist_single;
  TH1* output_hist_single_restrictive;

  // Macro to register the module
  DPP_MODULE_REGISTRATION_INTERFACE(falaise_skeleton_module_ptd);

};

////////////////////////////////////////////////////////////////////

// Macro to add the module in the global register of data processing modules:
DPP_MODULE_REGISTRATION_IMPLEMENT(falaise_skeleton_module_ptd, "FalaiseSkeletonModule_PTD")

falaise_skeleton_module_ptd::falaise_skeleton_module_ptd()
{
  std::ifstream inputFile("/sps/nemo/scratch/spratt/FalaiseSkeletonModules_test/stored_eres.txt");
  
  save_file = new TFile("energy_spectra_output_pair_selection.root", "RECREATE");
  output_hist = new TH1F("output_hist", "output_hist", 10000, 0, 12);
  output_hist_single = new TH1F("output_hist_single", "output_hist_single", 10000, 0, 12);
  output_hist_single_restrictive = new TH1F("output_hist_single_restrictive", "output_hist_single_restrictive", 10000, 0, 12);
}


falaise_skeleton_module_ptd::~falaise_skeleton_module_ptd()
{
  save_file->cd();
  output_hist->Write();
  output_hist_single->Write();
  output_hist_single_restrictive->Write();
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

  if ( module_properties.has_key("calo_details"))
    sd_calo_details = module_properties.fetch_boolean("calo_details");
  else sd_calo_details = false;

  if ( module_properties.has_key("tracker_details"))
    sd_tracker_details = module_properties.fetch_boolean("tracker_details");
  else sd_tracker_details = false;

  this->_set_initialized(true);
}

// -----------------------------------------------------------------------------------------
// PROCESS
// -----------------------------------------------------------------------------------------

dpp::chain_module::process_status falaise_skeleton_module_ptd::process (datatools::things & event)
{
  
  // Static variable to persist across events (Longterm variable)
  static geomtools::vector_3d long_term_vertex_coord;

  bool event_is_pair_production=false;

  // Skip processing if SD bank is not present
  if (!event.has("SD"))
    {
      std::cout << "======== no SD bank in event " << ptd_event_counter++ << " ========" << std::endl;
      event_number++;
      return dpp::base_module::PROCESS_SUCCESS;
    }

  // Retrieve the SD bank  
  const mctools::simulated_data & SD = event.get<mctools::simulated_data>("SD");

  size_t nb_tracker_step_hits = SD.has_step_hits("__visu.tracks") ? SD.get_step_hits("__visu.tracks").size() : 0;

  // -------------------------------------------------------------------
  // SELECTION LOGIC (Restored Tracker Gas Requirement)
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
        
        // 1. Identify Candidate Creation (Born in Foil)
        if (std::find(seen_track_ids.begin(), seen_track_ids.end(), track_id) == seen_track_ids.end()) {
             
             geomtools::vector_3d pos = a_step_hit->get_position_start();

             // Check for e+ from conversion in source foil
             if (process_name == "conv" && name == "e+" && material_name == "bb_source_material.basic") {
                 seen_track_ids.push_back(track_id);
                 // Initialize with reached_tracker = false
                 e_plus_candidates.push_back({track_id, parent_track_id, pos, false});
             }

             // Check for e- from conversion in source foil
             else if (process_name == "conv" && name == "e-" && material_name == "bb_source_material.basic") {
                 seen_track_ids.push_back(track_id);
                 // Initialize with reached_tracker = false
                 e_minus_candidates.push_back({track_id, parent_track_id, pos, false});
             }
        }

        // 2. Check if this step hit is inside the Tracking Gas
        if (material_name == "tracking_gas") {
            // Update e+ candidates
            for (auto & cand : e_plus_candidates) {
                if (cand.track_id == track_id) {
                    cand.reached_tracker = true;
                }
            }
            // Update e- candidates
            for (auto & cand : e_minus_candidates) {
                if (cand.track_id == track_id) {
                    cand.reached_tracker = true;
                }
            }
        }

      } // End loop over hits

      // -------------------------------------------------------------------
      // CHECK PAIR PRODUCTION CRITERIA
      // -------------------------------------------------------------------

      for (const auto& e_plus : e_plus_candidates) {
        for (const auto& e_minus : e_minus_candidates) {
            
            // Criteria A: Must share same Gamma Parent
            if (e_plus.parent_id != e_minus.parent_id) continue;

            // Criteria B: BOTH must have reached the tracker (Restored functionality)
            if (e_plus.reached_tracker == false || e_minus.reached_tracker == false) continue;

            // Criteria C: Calculate distance
            double dist_x = e_plus.position.x() - e_minus.position.x();
            double dist_y = e_plus.position.y() - e_minus.position.y();
            double dist_z = e_plus.position.z() - e_minus.position.z();
            double distance = std::sqrt(dist_x*dist_x + dist_y*dist_y + dist_z*dist_z);

            // Criteria D: Check if they are within 500mm of each other
            if (distance < 500.0) {
                
                event_is_pair_production = true;
                
                // Save coordinate to long-term variable
                long_term_vertex_coord = e_plus.position; 

                std::cout << "Event " << event_number << ": Pair Production Match Found!" << std::endl;
                std::cout << "  Separation: " << distance << " mm" << std::endl;
                
                goto end_pair_search; 
            }
        }
      }
      end_pair_search:;
    }


  // -------------------------------------------------------------------
  // PTD PROCESSING
  // -------------------------------------------------------------------






////////////////PTD////////////////////
////////////////PTD////////////////////
////////////////PTD////////////////////
////////////////PTD////////////////////
////////////////PTD////////////////////
////////////////PTD////////////////////
////////////////PTD////////////////////
////////////////PTD////////////////////
////////////////PTD////////////////////
////////////////PTD////////////////////





  if (!event.has("PTD"))
    {
      std::cout << "======== no PTD bank in event " << ptd_event_counter++ << " ========" << std::endl;
      event_number++;
      return dpp::base_module::PROCESS_SUCCESS;
    }

  // Retrieve the PTD bank  
  // Logic: Only fill histograms if it is NOT a pair production event
  if (event_is_pair_production == false) {

      const snemo::datamodel::particle_track_data & PTD = event.get<snemo::datamodel::particle_track_data>("PTD");
      std::vector<double> energy_vec;
      
      for (const datatools::handle<snemo::datamodel::particle_track> & particle : PTD.particles())
      {
          const auto& calorimeter_hits = particle->get_associated_calorimeter_hits();
          
          if (!calorimeter_hits.empty()) {
            double energy = calorimeter_hits[0].get().get_auxiliaries().fetch_real("edep_bcu"); 
            energy_vec.push_back(energy);
          }
      }

      if (energy_vec.size() >= 2) {
          output_hist->Fill(energy_vec.at(0) + energy_vec.at(1));
          output_hist_single->Fill(energy_vec.at(0));
          output_hist_single->Fill(energy_vec.at(1));

          if (energy_vec.at(0) + energy_vec.at(1) < 3.2) {
              output_hist_single_restrictive->Fill(energy_vec.at(0));
              output_hist_single_restrictive->Fill(energy_vec.at(1));
          }
      }
  }








////////////////PTD////////////////////
////////////////PTD////////////////////
////////////////PTD////////////////////
////////////////PTD////////////////////
////////////////PTD////////////////////





  event_number++;
  return dpp::base_module::PROCESS_SUCCESS;
}