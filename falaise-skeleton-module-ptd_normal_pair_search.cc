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

  TFile *save_file;
  TH1* output_hist;
  TH1* output_hist_rough;
  TH1* output_hist_single;
  TH1* output_hist_single_restrictive;
  TH2D* hist_time_vs_energy_tag;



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
  output_hist_rough = new TH1F("output_hist_rough", "output_hist_rough", 10000, 0, 10);
  output_hist_single = new TH1F("output_hist_single", "output_hist_single", 10000, 0, 10);
  output_hist_single_restrictive = new TH1F("output_hist_single_restrictive", "output_hist_single_restrictive", 10000, 0, 10);
  hist_time_vs_energy_tag = new TH2D("hist_time_vs_energy_tag", "hist_time_vs_energy_tag", 100,-10,20, 100,0,3);
  
}


falaise_skeleton_module_ptd::~falaise_skeleton_module_ptd()
{
  save_file->cd();
  output_hist->Write();
  output_hist_rough->Write();
  output_hist_single->Write();
  output_hist_single_restrictive->Write();
  hist_time_vs_energy_tag->Write();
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
      std::cout << "======== no PTD bank in event " << ptd_event_counter++ << " ========" << std::endl;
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
		std::cout<<"looping on particle"<<std::endl;
	    const auto& calorimeter_hits = particle->get_associated_calorimeter_hits();

    double energy = calorimeter_hits[0].get().get_auxiliaries().fetch_real("evis_bcu"); 
    double time = calorimeter_hits[0]->get_time() / CLHEP::ns; 
    std::cout<<std::endl;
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
    }
    
		
		std::cout<<event_number<<" "<<energy<<std::endl;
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
std::vector<double> time_vec_full;

if (!event.has("CD"))
    {
      std::cout << "======== no CD bank in event " << cd_event_counter++ << " ========" << std::endl;
      return dpp::base_module::PROCESS_SUCCESS;
    }

  // Retrieve the CD bank  
  const snemo::datamodel::calibrated_data & CD = event.get<snemo::datamodel::calibrated_data>("CD");
  std::cout << "======== CD bank of event " << cd_event_counter++ << " ========" << std::endl;

  // Browse calibrated calorimeter hits
  std::cout << "=> " << CD.calorimeter_hits().size() << " calo hit(s)" << std::endl;
  std::cout<<"after calo hits"<<std::endl;

  std::cout<<"in if statement"<<std::endl;
      for (const auto & calo_hit : CD.calorimeter_hits())
	{
    std::cout<<"geom_id"<<std::endl;
	  const geomtools::geom_id & calo_geom_id = calo_hit->get_geom_id();
    std::cout<<"get_time"<<std::endl;
	  const double calo_time_ns  = calo_hit->get_time() / CLHEP::ns;
    std::cout<<"get_energy"<<std::endl;
	  const double calo_energy_mev = calo_hit.get().get_auxiliaries().fetch_real("evis_bcu")  / CLHEP::MeV;

    bool unique =true;
    std::cout<<"starting energy vec full comparison"<<std::endl;
    if (energy_vec_full.size()>0){
    for (size_t i = 0;i<energy_vec_full.size();++i){
        if (energy_vec_full.at(i)==calo_energy_mev){
          unique=false;
        }
    }}
    if (unique==true){
        energy_vec_full.push_back(calo_energy_mev);
        time_vec_full.push_back(calo_time_ns);
    }
    

	  std::cout << " - " << calo_geom_id << "   time = " << calo_time_ns << " ns   edep = " << calo_energy_mev << " MeV" << std::endl;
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





 double gamma_tag_energy;
 double gamma_tag_time; 


if (energy_vec_full.size()==3 && energy_vec.size()==2){
std::cout<<"-----------------------------------------------------------"<<std::endl;
std::cout<<"energy full:"<<std::endl;
std::cout<<energy_vec_full.at(0)<<" "<<energy_vec_full.at(1)<<" "<<energy_vec_full.at(2)<<std::endl;
std::cout<<"selected:"<<std::endl;
for (int i=0;i<energy_vec.size();i++){
  std::cout<<energy_vec.at(i)<<std::endl;
}


for (int i=0;i<energy_vec_full.size();i++){
bool no_match = true;
  for (int j=0;j<energy_vec.size();j++){
  if (energy_vec_full.at(i)==energy_vec.at(j)){
    no_match=false;
  }}
  

  if (no_match==true){


    gamma_tag_energy = energy_vec_full.at(i);
    gamma_tag_time   = time_vec_full.at(i);

  }
  }

 std::cout<<"gamma tag: "<<gamma_tag_energy<<std::endl;

      double time_relative = gamma_tag_time - (time_vec.at(0)+time_vec.at(1))*0.5;

      std::cout<<time_relative<<"   "<<gamma_tag_time<<"   "<<time_vec.at(0)<<"   "<<time_vec.at(1)<<std::endl;

      hist_time_vs_energy_tag->Fill(time_relative,gamma_tag_energy);




  



if (gamma_tag_energy>0.15 && gamma_tag_energy<0.6 && time_relative>0){

output_hist->Fill(energy_vec.at(0)+energy_vec.at(1));

  }

output_hist_rough->Fill(energy_vec.at(0)+energy_vec.at(1));



	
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


















Event SNCuts::get_event_data(datatools::things &workItem)
{
    event.reset();
    event.set_event_number(eventNo);

    double totEne = 0.0;

    if (workItem.has("PTD"))
    {
        using namespace snemo::datamodel;

        snemo::datamodel::particle_track_data PTDbank = workItem.get<particle_track_data>("PTD");
        snemo::datamodel::ParticleHdlCollection PTDparticles = PTDbank.particles();

        for (auto &iParticle : PTDparticles)
        {
            PTDParticle *ptdparticle = new PTDParticle(); // explicitly creates instance of Particle class from this Cuts module, as there is a name clash with Bayeux

            const snemo::datamodel::particle_track &track = iParticle.get();
            if (particle_has_negative_charge(track))
            {
                ptdparticle->set_charge(-1);
            }
            else if (particle_has_neutral_charge(track))
            {
                ptdparticle->set_charge(0);
            }
            else if (particle_has_positive_charge(track))
            {
                ptdparticle->set_charge(1);
            }
            else if (particle_has_undefined_charge(track))
            {
                ptdparticle->set_charge(1000);
            }
            else
            {
                ptdparticle->set_charge(1001); // something fishy
            }

            if (track.has_vertices()) // check vertices
            {
                const std::vector<datatools::handle<snemo::datamodel::vertex>> &particle_vertices = track.get_vertices();

                for (
                    datatools::handle<vertex> iVertex : particle_vertices)
                {
                    snemo::datamodel::vertex vtx = iVertex.get(); // get the vertex

                    if (vtx.is_on_source_foil())
                    {
                        ptdparticle->set_foil_vertex_position(
                            vtx.get_spot().get_position().x(),
                            vtx.get_spot().get_position().y(),
                            vtx.get_spot().get_position().z());
                    }

                    else if (
                        vtx.is_on_main_calorimeter() ||
                        vtx.is_on_x_calorimeter() ||
                        vtx.is_on_gamma_veto())
                    {
                        ptdparticle->set_calo_vertex_position(
                            vtx.get_spot().get_position().x(),
                            vtx.get_spot().get_position().y(),
                            vtx.get_spot().get_position().z());
                    }
                }
            }

            if (track.has_associated_calorimeter_hits())
            {

                int assCaloHitNo = 0;

                const std::vector<datatools::handle<snemo::datamodel::calibrated_calorimeter_hit>> &assCaloHits = track.get_associated_calorimeter_hits();
                for (
                    datatools::handle<snemo::datamodel::calibrated_calorimeter_hit> iCaloHit : track.get_associated_calorimeter_hits())
                {
                    snemo::datamodel::calibrated_calorimeter_hit cch = iCaloHit.get();

                    ptdparticle->set_energy(cch.get_energy() / CLHEP::keV);                 // energy in keV
                    ptdparticle->set_energy_sigma_MeV(cch.get_sigma_energy() / CLHEP::MeV); // energy sigma in MeV
                    ptdparticle->set_time(cch.get_time() / CLHEP::ns);                      // calohit time in ns
                    ptdparticle->set_time_sigma(cch.get_sigma_time() / CLHEP::ns);          // calohit time sigma in ns

                    totEne += cch.get_energy() / CLHEP::keV;
                    assCaloHitNo++;
                }

                ptdparticle->set_associated_calo_hits_number(assCaloHitNo);
            }

            if (track.has_trajectory())
            {
                const snemo::datamodel::tracker_trajectory &trajectory = track.get_trajectory();

                ptdparticle->set_track_length(trajectory.get_pattern().get_shape().get_length());

                if (TMath::Abs(trajectory.get_pattern().get_first().x()) <= trajectory.get_pattern().get_last().x())
                {
                    double mul = (trajectory.get_pattern().get_first_direction().x() * trajectory.get_pattern().get_first().x() > 0) ? 1.0 : -1.0;
                    geomtools::vector_3d direction = trajectory.get_pattern().get_first_direction() * mul;
                }
                else
                {
                    double mul = (trajectory.get_pattern().get_last_direction().x() * trajectory.get_pattern().get_last().x() > 0) ? 1.0 : -1.0;
                    geomtools::vector_3d direction = trajectory.get_pattern().get_last_direction() * mul;
                }
            }

            event.add_particle(*ptdparticle);
            delete ptdparticle;
        }
        event.set_event_total_energy(totEne);
    }
    else
    {
        // std::cout << "No PTD Bank!!!\n";
        event.set_event_total_energy(-1);
    }

    if (workItem.has("SD"))
    {
        using namespace snemo::datamodel;

        // Get the SD data
        mctools::simulated_data SD = workItem.get<mctools::simulated_data>("SD");
        // Save data about primary event into primev
        genbb::primary_event primary_event = SD.get_primary_event();
        // Get the list with particle data into prcoll
        list<genbb::primary_particle> primary_particle = primary_event.get_particles();

        std::vector<int> processedTrackIDs; 
        int currentTrackID;
        bool trackWasProcessed = false;
        for (auto &iPrimaryParticle : primary_particle)
        {
            SDParticle *sdparticle = new SDParticle();

            sdparticle->set_charge(iPrimaryParticle.get_charge());
            sdparticle->set_energy(iPrimaryParticle.get_kinetic_energy());


            bool hasEscapedFoil = false;

            if (SD.has_step_hits("__visu.tracks")) 
            {
                for (UInt_t ihit = 0; ihit < SD.get_number_of_step_hits("__visu.tracks"); ihit++) 
                {
                    auto stepHit = SD.get_step_hit("__visu.tracks", ihit); // Cache step hit
                    currentTrackID = stepHit.get_track_id();

                    // Check if this track ID has already been processed
                    if (std::find(processedTrackIDs.begin(), processedTrackIDs.end(), currentTrackID) == processedTrackIDs.end()) 
                    {
                        sdparticle->set_trackID(currentTrackID);
                        // Process new track ID
                        if (    
                                stepHit.get_parent_track_id() == 0    && // we only care about the initial particles
                                stepHit.has_material_name()   == true && 
                                stepHit.get_material_name()   == "tracking_gas"
                            ) 
                        {
                            hasEscapedFoil = true;
                            processedTrackIDs.push_back(currentTrackID); // Mark as processed
                            break; // Exit loop for this track ID
                        }
                    } 
                }
            }
            sdparticle->set_has_escaped_foil(hasEscapedFoil);
            event.add_sd_particle(*sdparticle);
            delete sdparticle;
        }
    }
    else
    {
        // std::cout << "No SD Bank!!!\n";
    }


    if (workItem.has("CD"))
    {
        using namespace snemo::datamodel;

        snemo::datamodel::calibrated_data falaiseCDbank = workItem.get<calibrated_data>("CD");

        CDBank *SNCCDBank = new CDBank(); // SNCuts CD bank

        const std::vector<datatools::handle<snemo::datamodel::calibrated_calorimeter_hit>> &caloHits = falaiseCDbank.calorimeter_hits();

        for (
            const datatools::handle<snemo::datamodel::calibrated_calorimeter_hit> &calohit : caloHits)
        {
            CDHit *cdhit = new CDHit();
            int om_id = om_num(calohit.get().get_geom_id());
            cdhit->set_energy(calohit.get().get_energy() / CLHEP::keV);
            cdhit->set_om_gid(om_id); 
            SNCCDBank->add_calohit(*cdhit);

            delete cdhit;
        }

        event.add_cd_bank(*SNCCDBank);

        delete SNCCDBank;
    }
    else
    {
        // std::cout << "No CD Bank!!!\n";
    }

    return event;
}