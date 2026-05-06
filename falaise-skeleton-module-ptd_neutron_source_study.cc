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
// The module defined by this class 'falaise_skeleton_module_ptd' will be registered
// with the label ID 'FalaiseSkeletonModule_PTD' (to use in pipeline configuration file)
DPP_MODULE_REGISTRATION_IMPLEMENT(falaise_skeleton_module_ptd, "FalaiseSkeletonModule_PTD")

falaise_skeleton_module_ptd::falaise_skeleton_module_ptd()
{

  std::ifstream inputFile("/sps/nemo/scratch/spratt/FalaiseSkeletonModules_test/stored_eres.txt");
  
  save_file = new TFile("energy_spectra_output_om_correction.root", "RECREATE");
  output_hist = new TH1F("output_hist", "output_hist", 10000, 0, 10);
  output_hist_single = new TH1F("output_hist_single", "output_hist_single", 10000, 0, 10);
  output_hist_single_restrictive = new TH1F("output_hist_single_restrictive", "output_hist_single_restrictive", 10000, 0, 10);
  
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

dpp::chain_module::process_status falaise_skeleton_module_ptd::process (datatools::things & event)
{
  // Skip processing if PTD bank is not present
  if (!event.has("PTD"))
    {
      std::cout << "======== no PTD bank in event " << ptd_event_counter++ << " ========" << std::endl;
      return dpp::base_module::PROCESS_SUCCESS;
      event_number++;
    }

 

  // Retrieve the PTD bank  
  const snemo::datamodel::particle_track_data & PTD = event.get<snemo::datamodel::particle_track_data>("PTD");
		std::vector<double> energy_vec;
      vector<int>  particle_type;

  const auto & ptd_calo_hits = PTD.get_calorimeter_hits();
  std::cout << "=> " << ptd_calo_hits.size() << " calo hit(s)" << std::endl;


      for (const datatools::handle<snemo::datamodel::particle_track> & particle : PTD.particles())
	{
		std::cout<<"looping on particle"<<std::endl;
	    const auto& calorimeter_hits = particle->get_associated_calorimeter_hits();

    double energy = calorimeter_hits[0].get().get_auxiliaries().fetch_real("evis_bcu"); 
    std::cout<<energy<<std::endl;
		energy_vec.push_back(energy);
		std::cout<<event_number<<" "<<energy<<std::endl;
    }
	output_hist->Fill(energy_vec.at(0)+energy_vec.at(1));
  output_hist_single->Fill(energy_vec.at(0));
  output_hist_single->Fill(energy_vec.at(1));

  if (energy_vec.at(0)+energy_vec.at(1)<3.5){
      output_hist_single_restrictive->Fill(energy_vec.at(0));
      output_hist_single_restrictive->Fill(energy_vec.at(1));
  }


	event_number++;
  
  return dpp::base_module::PROCESS_SUCCESS;
}

