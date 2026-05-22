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

#include "CLHEP/Units/SystemOfUnits.h"

const double CALO_ADC2MV = 2500./4096; // in mV/tick
const double CALO_SAMPLING_PERIOD_NS = 0.390625; // in ns
const double CALO_TDC2SEC = 6.25E-9; // in seconds
const double TRACKER_TDC2SEC = 12.5E-9; // in seconds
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
  
  ofstream log_file;
  TFile *save_file;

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

}


falaise_skeleton_module_ptd::~falaise_skeleton_module_ptd()
{


  save_file->cd();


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




dpp::chain_module::process_status falaise_skeleton_module_ptd::process(datatools::things & event) {


//////////////////////////////////////
////FIND TIME OF THE EVENT////////////
//////////////////////////////////////

const auto & eh = event.get<snemo::datamodel::event_header>("EH");
const auto & timestamp = eh.get_timestamp();
int64_t ts_seconds = timestamp.get_seconds();
int64_t ts_ps = timestamp.get_picoseconds();

//std::cout<<"Event number: "<<event_number<<std::endl;


  const snemo::datamodel::unified_digitized_data & UDD = event.get<snemo::datamodel::unified_digitized_data>("UDD");



//////////////////////////////////////////////////////////////////
////////////////////////UDD VARIABLES/////////////////////////////
//////////////////////////////////////////////////////////////////

// Skip processing if UDD bank is not present
if (!event.has("UDD"))
  {

    return dpp::base_module::PROCESS_SUCCESS;
  }
const auto & udd_tracker_hits = UDD.get_tracker_hits();


 for (const auto & udd_tracker_hit : udd_tracker_hits)
	{
	  const geomtools::geom_id & udd_tracker_geom_id = udd_tracker_hit->get_geom_id();
    int tracker_id_UDD = snemo::datamodel::gg_num(udd_tracker_geom_id);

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

  if (udd_tracker_front_times.has_anode_time(R0)){
    t0_udd = udd_tracker_front_times.get_anode_time(R0) * TRACKER_TDC2nSEC;
}

  if (udd_tracker_front_times.has_anode_time(R1)){
    t1_udd = udd_tracker_front_times.get_anode_time(R1) * TRACKER_TDC2nSEC;
}

  if (udd_tracker_front_times.has_anode_time(R2)){
    t2_udd = udd_tracker_front_times.get_anode_time(R2) * TRACKER_TDC2nSEC;
}

  if (udd_tracker_front_times.has_anode_time(R3)){
    t3_udd = udd_tracker_front_times.get_anode_time(R3) * TRACKER_TDC2nSEC;
}

  if (udd_tracker_front_times.has_anode_time(R4)){
    t4_udd = udd_tracker_front_times.get_anode_time(R4) * TRACKER_TDC2nSEC;
}

  if (udd_tracker_front_times.has_bottom_cathode_time()){
    t5_udd = udd_tracker_front_times.get_bottom_cathode_time() * TRACKER_TDC2nSEC;
}

  if (udd_tracker_front_times.has_top_cathode_time()){
    t6_udd = udd_tracker_front_times.get_top_cathode_time() * TRACKER_TDC2nSEC;
}


}

  event_number++;
  return dpp::base_module::PROCESS_SUCCESS;

}



