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
  
 
  ofstream event_num_file;
  TFile *save_file;
  TH1* output_hist;
  TH1* output_hist_rough;
  TH1* output_hist_single;
  TH1* output_hist_single_restrictive;
  TH2D* hist_time_vs_energy_tag;

  TH2D* time_of_other_gammas;
  TH1D* calo1_minus_calo234;
  TH1D* energy_spec_full;
  TH1D* energy_spec_full_all;
  TH1D* events_numbers;
  TH2D* energy_spec_2d;

  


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
  event_num_file.open("output_events.txt");
  save_file = new TFile("positronium_analysis.root", "RECREATE");
  output_hist = new TH1F("output_hist", "output_hist", 10000, 0, 10);
  output_hist_rough = new TH1F("output_hist_rough", "output_hist_rough", 10000, 0, 10);
  output_hist_single = new TH1F("output_hist_single", "output_hist_single", 10000, 0, 10);
  output_hist_single_restrictive = new TH1F("output_hist_single_restrictive", "output_hist_single_restrictive", 10000, 0, 10);
  hist_time_vs_energy_tag = new TH2D("hist_time_vs_energy_tag", "hist_time_vs_energy_tag", 100,-10,20, 100,0,3);
  
  time_of_other_gammas= new TH2D("time_of_other_gammas", "time_of_other_gammas", 100,-20,50, 100,-20,50);
  calo1_minus_calo234 = new TH1D("calo1_minus_calo234", "calo1_minus_calo234", 100,-200,200);
  energy_spec_full = new TH1D("energy_spec_full", "energy_spec_full", 100,0,10);
  energy_spec_full_all = new TH1D("energy_spec_full_all", "energy_spec_full_all", 100,0,10);
  events_numbers = new TH1D("events_numbers", "events_numbers", 10000,0,10000);
  energy_spec_2d = new TH2D("energy_spec_2d", "energy_spec_2d", 100,-200,200, 100,0,10);


  

}


falaise_skeleton_module_ptd::~falaise_skeleton_module_ptd()
{
  save_file->cd();
  time_of_other_gammas->Write();
  calo1_minus_calo234->Write();
  energy_spec_full->Write();
  energy_spec_full_all->Write();
  events_numbers->Write();
  energy_spec_2d->Write();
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

dpp::chain_module::process_status falaise_skeleton_module_ptd::process (datatools::things & event)
{
  // Skip processing if PTD bank is not present





  ///////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////
  /////////////////////////////LOAD IN PTD///////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////

  if (!event.has("PTD"))
    {
     // std::cout << "======== no PTD bank in event " << ptd_event_counter++ << " ========" << std::endl;
      return dpp::base_module::PROCESS_SUCCESS;
      event_number++;
    }

 

  // Retrieve the PTD bank  
  const snemo::datamodel::particle_track_data & PTD = event.get<snemo::datamodel::particle_track_data>("PTD");
		std::vector<double> energy_vec;
    std::vector<double> time_vec;
      vector<int>  particle_type;



      for (const datatools::handle<snemo::datamodel::particle_track> & particle : PTD.particles())
	{
		//std::cout<<"looping on particle"<<std::endl;
    
	    const auto& calorimeter_hits = particle->get_associated_calorimeter_hits();
  //  std::cout<<"trying to get energy"<<std::endl;
  if (!calorimeter_hits.empty())
{
    double energy = calorimeter_hits[0]->get_energy() / CLHEP::MeV; 
   // std::cout<<"trying to get time"<<std::endl; 
    double time = calorimeter_hits[0]->get_time() / CLHEP::ns; 
  //  std::cout<<std::endl;
    bool unique =true;
    if (energy_vec.size()>0){
    for (size_t i = 0;i<energy_vec.size();++i){
        if (energy_vec.at(i)==energy){
          unique=false;
        }
    }}
    if (unique==true){
        energy_vec.push_back(energy);
        time_vec.push_back(time);
    //    std::cout<<"energy: "<<energy<<std::endl;
    }
    
    
    }

		
    }


  ///////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////
  /////////////////////////////LOAD IN UDD///////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////



std::vector<double> energy_vec_full;
std::vector<double> omnum_vec_full;
std::vector<double> time_vec_full;
std::vector<std::array<int, 4>> SWCR_vector;

if (!event.has("CD"))
    {
   //   std::cout << "======== no CD bank in event " << cd_event_counter++ << " ========" << std::endl;
      return dpp::base_module::PROCESS_SUCCESS;
    }

  // Retrieve the CD bank  
  const snemo::datamodel::calibrated_data & CD = event.get<snemo::datamodel::calibrated_data>("CD");
//  std::cout << "======== CD bank of event " << cd_event_counter++ << " ========" << std::endl;

  // Browse calibrated calorimeter hits
 // std::cout << "=> " << CD.calorimeter_hits().size() << " calo hit(s)" << std::endl;
 // std::cout<<"after calo hits"<<std::endl;

 // std::cout<<"in if statement"<<std::endl;
      for (const auto & calo_hit : CD.calorimeter_hits())
	{
   // std::cout<<"geom_id"<<std::endl;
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




   // std::cout<<"get_time"<<std::endl;
	  const double calo_time_ns  = calo_hit->get_time() / CLHEP::ns;
   // std::cout<<"get_energy"<<std::endl;
	  const double calo_energy_mev = calo_hit->get_energy() / CLHEP::MeV;

    bool unique =true;
   // std::cout<<"starting energy vec full comparison"<<std::endl;
    if (energy_vec_full.size()>0){
    for (size_t i = 0;i<energy_vec_full.size();++i){
        if (energy_vec_full.at(i)==calo_energy_mev){
          unique=false;
        }
    }}
    if (unique==true){
        energy_vec_full.push_back(calo_energy_mev);
        time_vec_full.push_back(calo_time_ns);
        SWCR_vector.push_back(SWCR);
    }
    

	 // std::cout << " - " << calo_geom_id << "   time = " << calo_time_ns << " ns   edep = " << calo_energy_mev << " MeV" << std::endl;
	}
    












  ///////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////
  /////////////////////////////////PROCESS///////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////////////////////////////////////////





 std::vector<double> gamma_tag_energy;
 std::vector<double> gamma_tag_time; 
//std::cout<<"energy vec full size : "<<energy_vec_full.size()<<std::endl;

if (energy_vec_full.size()==4 && energy_vec.size()==1){
if (check_omnums(SWCR_vector)==true){

//std::cout<<"-----------------------------------------------------------"<<std::endl;
//std::cout<<"energy full:"<<std::endl;
//std::cout<<energy_vec_full.at(0)<<" "<<energy_vec_full.at(1)<<" "<<energy_vec_full.at(2)<<std::endl;
//std::cout<<"selected:"<<std::endl;
for (int i=0;i<energy_vec.size();i++){
//  std::cout<<energy_vec.at(i)<<std::endl;
}

for (int i=0;i<energy_vec_full.size();i++){
bool no_match = true;
  for (int j=0;j<energy_vec.size();j++){
  if (energy_vec_full.at(i)==energy_vec.at(j)){
    no_match=false;
  }}
  
  if (no_match==true){
    //std::cout<<"gamma tag: "<<energy_vec_full.at(i)<<std::endl;
    //std::cout<<"gamma tag: "<<time_vec_full.at(i)<<std::endl;
    gamma_tag_energy.push_back(energy_vec_full.at(i));
    gamma_tag_time.push_back(time_vec_full.at(i));

  }
  }




//sorting the order

      // Create a vector of indices
    std::vector<size_t> indices(gamma_tag_time.size());
    for (size_t i = 0; i < indices.size(); ++i) {
        indices[i] = i;
    }

    // Sort the indices based on the values in gamma_tag_time
    std::sort(indices.begin(), indices.end(), [&gamma_tag_time](size_t i1, size_t i2) {
        return gamma_tag_time[i1] < gamma_tag_time[i2];
    });

    // Create reordered vectors
    std::vector<double> sorted_energy(gamma_tag_energy.size());
    std::vector<double> sorted_time(gamma_tag_time.size());
    for (size_t i = 0; i < indices.size(); ++i) {
        sorted_energy[i] = gamma_tag_energy[indices[i]];
        sorted_time[i] = gamma_tag_time[indices[i]];
    }

    // Replace the original vectors with the sorted ones
    gamma_tag_energy = sorted_energy;
    gamma_tag_time = sorted_time;

//sorting the order



 
      time_of_other_gammas->Fill(gamma_tag_time.at(1)-gamma_tag_time.at(0),gamma_tag_time.at(2)-gamma_tag_time.at(0),1);
      if (abs(gamma_tag_time.at(1)-gamma_tag_time.at(0))<10 && abs(gamma_tag_time.at(2)-gamma_tag_time.at(0))<10){

        calo1_minus_calo234->Fill(time_vec.at(0)-gamma_tag_time.at(0),1);
        energy_spec_2d->Fill(gamma_tag_time.at(0)-time_vec.at(0),energy_vec_full.at(0)+energy_vec_full.at(1)+energy_vec_full.at(2)+energy_vec_full.at(3),1);

        if ((gamma_tag_time.at(0)-time_vec.at(0))>30){
              energy_spec_full->Fill(energy_vec_full.at(0)+energy_vec_full.at(1)+energy_vec_full.at(2)+energy_vec_full.at(3),1);
              events_numbers->Fill(event_number,1);

              event_num_file << event_number << std::endl;
         

        }
        energy_spec_full_all->Fill(energy_vec_full.at(0)+energy_vec_full.at(1)+energy_vec_full.at(2)+energy_vec_full.at(3),1);
         


      }




}}






//std::cout<<"---------------------------------------END OF EVENT---------------------------------------"<<std::endl;
	event_number++;
  
  return dpp::base_module::PROCESS_SUCCESS;
}















