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
  
  save_file = new TFile("energy_spectra_output_pair_selection_om_correction.root", "RECREATE");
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




////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////SD


  int ep_counter=0;
int em_counter=0;
 double counter_ncap=0;
 bool event_passed_already=false;



  bool event_is_pair_production=false;
  //cout<<sd_event_counter<<endl;
  // Skip processing if SD bank is not present



  if (!event.has("SD"))
    {
      std::cout << "======== no SD bank in event " << ptd_event_counter++ << " ========" << std::endl;
      event_number++;
      return dpp::base_module::PROCESS_SUCCESS;
    }

  // Retrieve the SD bank  
  const mctools::simulated_data & SD = event.get<mctools::simulated_data>("SD");
 // std::cout << "======== SD bank of event " << sd_event_counter++ << " ========" << std::endl;
  // Calorimeter step hit categories (3 differents labels)
  const std::vector<std::string> calo_hit_categories = {"calo", "xcalo", "gveto"};


/////

  
      if (SD.has_data())
        {
         double trueVertexX = SD.get_vertex().x();
         double trueVertexY = SD.get_vertex().y();
         double trueVertexZ= SD.get_vertex().z();
          mctools::simulated_data::primary_event_type primaryEvent=SD.get_primary_event ();
       //   cout<<trueVertexX<<" "<<trueVertexY<<" "<<trueVertexZ<<endl;
          for (size_t i=0;i<primaryEvent.get_number_of_particles();++i)// should be 2 particles for 0nubb
            {
              genbb::primary_particle trueParticle= primaryEvent.get_particle(i);
              const std::string name1 = trueParticle.get_particle_label();
              double energy=trueParticle.get_kinetic_energy();
              double type=trueParticle.get_type();
           //   cout<<name1<<endl;

          

              // Populate the two highest true energies
            }
        }


////
  


  size_t nb_tracker_step_hits = SD.has_step_hits("__visu.tracks") ? SD.get_step_hits("__visu.tracks").size() : 0;
 // std::cout << "=> " << nb_tracker_step_hits << " 'gg' step hit(s)" << std::endl;



  
geomtools::vector_3d pos_previous_last_hit;
geomtools::vector_3d pos_last_hit;


vector<int> e_plus_track_id;
vector<int> e_minus_track_id;

vector<int> e_plus_passed_track_id;
vector<int> e_minus_passed_track_id;

vector<int> e_plus_parent_track_id;
vector<int> e_minus_parent_track_id;
vector<int> gamma_in_foil_track_id;

bool e_minus_passed=false;
bool e_plus_passed=false;

int step_hit_counter=0;
bool crossed_volume=false;

double sum_energy_lost=0;

  if ( (nb_tracker_step_hits > 0))
    {
      // Browse the tracker step hits


      for (const auto & a_step_hit : SD.get_step_hits("__visu.tracks"))
	{
	 
	  const std::string name = a_step_hit->get_particle_name();

    //int cell_num = nb_tracker_step_hits->get_track_id();

  const std::string process_name = a_step_hit->get_creator_process_name();

 const bool has_process = a_step_hit->has_creator_process_name();

 const std::string volume_name  = a_step_hit->get_g4_volume_name();

 const bool has_material_name = a_step_hit->base_step_hit::has_material_name();

 const std::string material_name = a_step_hit->base_step_hit::get_material_name();


  geomtools::vector_3d pos_previous = a_step_hit->get_position_start();
  geomtools::vector_3d pos = a_step_hit->get_position_stop();

 geomtools::vector_3d mom = a_step_hit->get_momentum_start();
 geomtools::vector_3d mom_stop = a_step_hit->get_momentum_start();


 double energy_lost  =a_step_hit->get_energy_deposit() ;



const int track_id = a_step_hit->get_track_id();

const int parent_track_id = a_step_hit->get_parent_track_id();

//event_num_file<<"event: "<<sd_event_counter<<"   process_name: "<<process_name<<" material name: "<<material_name<<" particle:  "<<name<<"  track_id: "<<track_id<<"   parent track id: "<<parent_track_id<<"   mom: "<<mom<<endl;



//////check gamma in source foil
if (material_name=="bb_source_material.basic" && name=="gamma" && std::find(gamma_in_foil_track_id.begin(), gamma_in_foil_track_id.end(), track_id) == gamma_in_foil_track_id.end()){
gamma_in_foil_track_id.push_back(track_id);


std::cout<<"gamma in foil"<<std::endl;
}


//////check e+ pair produced
if (process_name=="conv" && name =="e+" && std::find(e_plus_track_id.begin(), e_plus_track_id.end(), track_id) != e_plus_track_id.end() && material_name=="bb_source_material.basic"){
e_plus_track_id.push_back(track_id);

std::cout<<"e+ seen"<<std::endl;
}

//////check e- pair produced
if (process_name=="conv" && name =="e+" && std::find(e_minus_track_id.begin(), e_minus_track_id.end(), track_id) != e_minus_track_id.end() && material_name=="bb_source_material.basic"){
e_minus_track_id.push_back(track_id);

std::cout<<"e- seen"<<std::endl;
}





if (process_name=="conv" && name =="e-" && std::find(e_minus_track_id.begin(), e_minus_track_id.end(), track_id) == e_minus_track_id.end() && material_name=="tracking_gas" && e_minus_passed==false){
e_minus_passed_track_id.push_back(track_id);
e_minus_parent_track_id.push_back(parent_track_id);
e_minus_passed=true;


std::cout<<"e- passed"<<std::endl;
}




if (process_name=="conv" && name =="e+" && std::find(e_plus_track_id.begin(), e_plus_track_id.end(), track_id) == e_plus_track_id.end() && material_name=="tracking_gas" && e_plus_passed==false){
e_plus_passed_track_id.push_back(track_id);
e_plus_parent_track_id.push_back(parent_track_id);
e_plus_passed=true;


std::cout<<"e+ passed"<<std::endl;
}


 step_hit_counter+=1;
}

for (int b=0; b<gamma_in_foil_track_id.size(); b++){
 
for (int c=0; c<e_plus_passed_track_id.size(); c++){
  for (int d=0; d<e_minus_passed_track_id.size(); d++){
    
std::cout<<gamma_in_foil_track_id.at(b)<<"  "<<e_plus_parent_track_id.at(c)<<"  "<<e_minus_parent_track_id.at(d)<<std::endl;

if (gamma_in_foil_track_id.at(b)==e_plus_parent_track_id.at(c) && gamma_in_foil_track_id.at(b)==e_minus_parent_track_id.at(d)){
event_is_pair_production=true;

}

    }
  }
}
  }














////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////PTD
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////
////////////////////////////////////////////////////////






  if (!event.has("PTD"))
    {
      std::cout << "======== no PTD bank in event " << ptd_event_counter++ << " ========" << std::endl;
      return dpp::base_module::PROCESS_SUCCESS;
      event_number++;
    }

  // Retrieve the PTD bank  


if (event_is_pair_production==false){

  const snemo::datamodel::particle_track_data & PTD = event.get<snemo::datamodel::particle_track_data>("PTD");
		std::vector<double> energy_vec;
      vector<int>  particle_type;
      for (const datatools::handle<snemo::datamodel::particle_track> & particle : PTD.particles())
	{




		std::cout<<"looping on particle"<<std::endl;
	    const auto& calorimeter_hits = particle->get_associated_calorimeter_hits();
		double energy = calorimeter_hits[0].get().get_auxiliaries().fetch_real("evis_bcu"); 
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




}




	event_number++;
  
  return dpp::base_module::PROCESS_SUCCESS;
}

