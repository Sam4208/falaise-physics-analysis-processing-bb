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
  
  TH1D* time_hist;
  TH2D* gamma_tag_energy_2d_hist;
  TH1D* gamma_tag_energy_hist;
  TH1D* gamma_tag_energy_hist_select_7;
  TH1D* gamma_tag_energy_hist_select_5;
  TH1D* candidate_energy_hist;
  int counter_tracks_per_event[16] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
  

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
  save_file = new TFile("analysis_output.root", "RECREATE");
  time_hist = new TH1D("time_hist", "time_hist", 100, -30, 30);
  gamma_tag_energy_2d_hist = new TH2D("gamma_tag_energy_2d_hist", "gamma_tag_energy_2d_hist", 100,0,10,100, -10, 10);
  gamma_tag_energy_hist = new TH1D("gamma_tag_energy_hist", "gamma_tag_energy_hist", 100, 0, 10);
  gamma_tag_energy_hist_select_5 = new TH1D("gamma_tag_energy_hist_select_5", "gamma_tag_energy_hist_select_5", 100, 0, 10);
  gamma_tag_energy_hist_select_7 = new TH1D("gamma_tag_energy_hist_select_7", "gamma_tag_energy_hist_select_7", 100, 0, 10);
  candidate_energy_hist = new TH1D("candidate_energy_hist", "candidate_energy_hist", 100, 0, 10);
  

}


falaise_skeleton_module_ptd::~falaise_skeleton_module_ptd()
{
  save_file->cd();
  time_hist->Write();
  gamma_tag_energy_2d_hist->Write();
  gamma_tag_energy_hist->Write();
  gamma_tag_energy_hist_select_7->Write();
  gamma_tag_energy_hist_select_5->Write();
  candidate_energy_hist->Write();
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

if (energy_vec_full.size()>3 && energy_vec.size()==2){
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
    

time_hist->Fill(time_vec.at(0)-time_vec.at(1));
bool tag_0_positron = false;
bool tag_1_positron = false;
int gamma_tag_index=-1;

if (abs(time_vec.at(0)-time_vec.at(1))<1){


for (int i=0;i<gamma_tag_time.size();i++){
if (gamma_tag_time.at(i)>(time_vec.at(0)) && gamma_tag_time.at(i)>(time_vec.at(1)) && gamma_tag_energy.at(i)>0.15 && gamma_tag_energy.at(i)<0.6){
 gamma_tag_index = i;}}



if (gamma_tag_index!=-1){
candidate_energy_hist->Fill(energy_vec.at(0)+energy_vec.at(1));
for (int i=0;i<gamma_tag_time.size();i++){
  if (i!=gamma_tag_index && gamma_tag_time.at(i)<(time_vec.at(0)+time_vec.at(1))*0.5){
gamma_tag_energy_hist->Fill(gamma_tag_energy.at(i));


if (energy_vec.at(0)+energy_vec.at(1)>4.7 && energy_vec.at(0)+energy_vec.at(1)<5.3){
gamma_tag_energy_hist_select_5->Fill(gamma_tag_energy.at(i));
}
if (energy_vec.at(0)+energy_vec.at(1)>6 && energy_vec.at(0)+energy_vec.at(1)<7){
gamma_tag_energy_hist_select_7->Fill(gamma_tag_energy.at(i));
}

}



}
  }

//gamma_tag_energy_2d_hist->Fill(gamma_tag_energy.at(0),gamma_tag_time.at(0)-((time_vec.at(0)+time_vec.at(1))*0.5));   
  
  }

}}

if (energy_vec.size()<16){
counter_tracks_per_event[energy_vec.size()] +=1;}
std::cout<<"Tracks per event: "<<std::endl;
for (int i=0;i<16;i++){

  std::cout<<i<<" : "<<counter_tracks_per_event[i]<<"     "<<counter_tracks_per_event[i]*pow(event_number,-1)<<std::endl;
}
//std::cout<<"---------------------------------------END OF EVENT---------------------------------------"<<std::endl;
	event_number++;
  
  return dpp::base_module::PROCESS_SUCCESS;
}











//const snemo::datamodel::tracker_trajectory &trajectory = track.get_trajectory();

    //            ptdparticle->set_track_length(trajectory.get_pattern().get_shape().get_length()



