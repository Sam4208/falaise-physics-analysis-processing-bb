cmake_minimum_required(VERSION 3.9)

project(FalaiseSkeletonModules)

find_package(Falaise REQUIRED)

add_library(FalaiseSkeletonModules SHARED
            falaise-skeleton-module-udd.cc
            falaise-skeleton-module-sd_cutter.cc
            falaise-skeleton-module-cd_cutter.cc
            falaise-skeleton-module-tcd.cc
            falaise-skeleton-module-ttd.cc
            falaise-skeleton-module-ptd_vert_pos_04_2026.cc)#falaise-skeleton-module-ptd_general_analysis.cc #falaise-skeleton-module-ptd_ambe_cool_off_jan2026.cc #PTD_PHYSICS_TOPOLOGY_EXTRACTOR.cc #falaise-skeleton-module-ptd_general_analysis_pair_prod.cc #mathis_code_ptd_reader.cc

target_link_libraries(FalaiseSkeletonModules Falaise::FalaiseModule)

configure_file("falaise-skeleton-module-pipeline.conf.in" "falaise-skeleton-module-pipeline.conf")
