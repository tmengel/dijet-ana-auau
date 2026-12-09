#ifndef _FUN4ALL_DIJETS_SIM_C_
#define _FUN4ALL_DIJETS_SIM_C_

#include <GlobalVariables.C>

#include <G4_CEmc_Spacal.C>
#include <G4_HcalIn_ref.C>
#include <G4_HcalOut_ref.C>
#include <G4_Input.C>

#include <HIJetReco.C>

#include <Calo_Calib.C>

#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllDstOutputManager.h>
#include <fun4all/Fun4AllUtils.h>

#include <ffamodules/CDBInterface.h>

#include <phool/recoConsts.h>

#include <mbd/MbdReco.h>

#include <epd/EpdReco.h>

#include <zdcinfo/ZdcReco.h>

#include <globalvertex/GlobalVertexReco.h>

#include <centrality/CentralityReco.h>

#include <calotrigger/MinimumBiasClassifier.h>

#include <jetbase/FastJetOptions.h>
#include <jetbase/JetCalib.h>

#include <calotrigger/TriggerRunInfoReco.h>

#include <jetbackground/DetermineTowerRho.h>
#include <jetbackground/TowerRho.h>
#include <jetbackground/FastJetAlgoSub.h>
#include <jetbackground/RetowerCEMC.h>
#include <jetbackground/SubtractTowersRho.h>
#include <jetbackground/SubtractTowersRhov1.h>

#include <myana/EventSelector.h>
#include <myana/MinBiasCut.h>
#include <myana/ZVertexCut.h>
#include <myana/TriggerSelect.h>
#include <myana/AnaTreev1.h>
#include <myana/HijingTowerLoader.h>
#include <myana/RhoEtaCalibLookup.h>


R__LOAD_LIBRARY( libfun4all.so )
R__LOAD_LIBRARY( libffamodules.so )
R__LOAD_LIBRARY( libmbd.so )
R__LOAD_LIBRARY( libepd.so )
R__LOAD_LIBRARY( libzdcinfo.so )
R__LOAD_LIBRARY( libglobalvertex.so )
R__LOAD_LIBRARY( libcentrality.so )
R__LOAD_LIBRARY( libcalotrigger.so )
R__LOAD_LIBRARY( libjetbase.so )
R__LOAD_LIBRARY( libjetbackground.so )

R__LOAD_LIBRARY( libmyana.so )


TowerJetInput * GetTowerInput( 
    const Jet::SRC src, 
    const std::string & prefix = "TOWERINFO_CALIB" 
);

std::string GetHijingTreePath( const std::string & dstfile );

// jet10_hijing  jet20_hijing  jet30_hijing  mb_hijing
// [tmengel@sphnxuser02 dsts]$ cd jet10_hijing/
// [tmengel@sphnxuser02 jet10_hijing]$ ls
// scaled  unsclaed
// [tmengel@sphnxuser02 jet10_hijing]$ ls scaled | more
// DST_SCALED_jet10_hijing31_pass2-00000.root
// DST_SCALED_jet10_hijing31_pass2-00001.root

void Fun4All_Dijets_Sim (
    const int nEvents               = 10,
    const int jetId                 = 10,
    const std::string & infile      = "/sphenix/tg/tg01/jets/tmengel/ppg14/sim_scaling/08_14_2026_v001/dsts/jet10_hijing/scaled/DST_SCALED_jet10_hijing31_pass2-00000.root",
    const std::string & outfile     = "sim_output_ana.root",
    // HIJING-only towers of the same segment (pass-1 CALO_TREE) for the
    // PYTHIA/HIJING split of the jets: "" = derive from infile, "none" = no split
    const std::string & hijingfile  = "",
    // RetowerCEMC: a retowered tower is flagged bad when its dead area fraction
    // is > frac_cut (1.0 = never); rescale scales the live energy up to the full area
    const float retower_frac_cut    = 1.0,
    const bool retower_rescale      = false
)
{

    std::cout << "Fun4All_UEScaling_Pass3" << std::endl;
    std::cout << "\tRetowerCEMC frac_cut " << retower_frac_cut << ", rescale " << retower_rescale << std::endl;

    Enable::VERBOSITY = 0;

    const std::string & cdbtag = "MDC2";
    const int run_number = 31;
    Enable::CDB = true;

    // DST_UNSCALED_* holds the HIJING as simulated; everything else is taken to
    // be DST_SCALED_*, where pass 2 scaled the HIJING towers by 1.11
    const bool is_scaled = ( infile.find( "DST_UNSCALED_" ) == std::string::npos );
    const float ue_scale_factor = is_scaled ? 1.11 : 1.0;

    std::string hijing_tree = hijingfile;
    if ( hijing_tree.empty() ) hijing_tree = GetHijingTreePath( infile );
    if ( hijing_tree == "none" ) hijing_tree = "";
    if ( !hijing_tree.empty() && gSystem -> AccessPathName( hijing_tree.c_str() ) )
    {
        std::cout << "\tHIJING-only tower tree " << hijing_tree << " not found, no PYTHIA/HIJING split" << std::endl;
        hijing_tree = "";
    }
    std::cout << "\tUE scale factor " << ue_scale_factor << ", HIJING-only towers: " << ( hijing_tree.empty() ? "none" : hijing_tree ) << std::endl;
        
    auto * se = Fun4AllServer::instance();
    se -> Verbosity( 1 );

    auto * rc = recoConsts::instance();
    rc -> set_StringFlag( "CDB_GLOBALTAG", cdbtag );
    rc -> set_uint64Flag( "TIMESTAMP", run_number );

    auto * cdb = CDBInterface::instance();
    cdb -> Verbosity( Enable::VERBOSITY );
    
    auto * flag = new FlagHandler();
    se -> registerSubsystem( flag );

    auto * input = new Fun4AllDstInputManager( "DSTINPUT" );
    std::cout << "\tAdding input file: " << infile << std::endl;
    input -> AddFile( infile );
    input -> Verbosity( Enable::VERBOSITY );
    se -> registerInputManager( input );

    auto * rcemc = new RetowerCEMC( "RetowerCEMC" );
    rcemc -> set_towerinfo( true );
    rcemc -> set_frac_cut( retower_frac_cut );
    rcemc -> set_do_rescale( retower_rescale );
    rcemc -> set_towerNodePrefix( HIJETS::tower_prefix );
    rcemc -> Verbosity( Enable::VERBOSITY );
    se -> registerSubsystem( rcemc );

    auto * mb = new MinimumBiasClassifier(  "MinimumBiasClassifier" );
    mb -> setIsSim( true );
    mb -> setOverwriteScale( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/scales/cdb_centrality_scale_1.root" );
    mb -> setOverwriteVtx( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/vertexscales/cdb_centrality_vertex_scale_1.root" );
    mb -> Verbosity( Enable::VERBOSITY );
    se -> registerSubsystem( mb );

    auto * cr = new CentralityReco( "CentralityReco" );
    cr -> setOverwriteScale( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/scales/cdb_centrality_scale_1.root" );
    cr -> setOverwriteVtx( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/vertexscales/cdb_centrality_vertex_scale_1.root" );
    cr -> setOverwriteDivs( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/divs/cdb_centrality_1.root" );
    cr -> Verbosity( Enable::VERBOSITY );
    se -> registerSubsystem( cr );

    auto * es = new EventSelector( "EventSelector" );
    es -> Verbosity( Enable::VERBOSITY );
    auto * mbc = new MinBiasCut();
    mbc -> SetNodeName( "MinimumBiasInfo" );
    es -> AddCut( mbc );
    // auto * zvc = new ZVertexCut( 60.0, -60.0 );
    // zvc -> SetNodeName( "GlobalVertexMap" );
    // es -> AddCut( zvc );
    es -> PrintCuts();
    se -> registerSubsystem( es );

    if ( !hijing_tree.empty() )
    {
        // TOWERINFO_HIJING_{CEMC,HCALIN,HCALOUT}: the HIJING part of every tower
        auto * htl = new HijingTowerLoader( hijing_tree );
        htl -> set_scale_factor( ue_scale_factor );
        htl -> set_input_tower_prefix( "TOWERINFO_CALIB" );
        htl -> set_output_tower_prefix( "TOWERINFO_HIJING" );
        htl -> Verbosity( Enable::VERBOSITY );
        se -> registerSubsystem( htl );

        // retowered exactly like TOWERINFO_CALIB_CEMC_RETOWER above
        auto * rcemc_hijing = new RetowerCEMC( "RetowerCEMC_HIJING" );
        rcemc_hijing -> set_towerinfo( true );
        rcemc_hijing -> set_frac_cut( retower_frac_cut );
        rcemc_hijing -> set_do_rescale( retower_rescale );
        rcemc_hijing -> set_towerNodePrefix( "TOWERINFO_HIJING" );
        rcemc_hijing -> Verbosity( Enable::VERBOSITY );
        se -> registerSubsystem( rcemc_hijing );
    }

    auto * tjr = new JetReco( "TowerJetReco" );
    for ( const auto & src : { Jet::CEMC_TOWERINFO_RETOWER, Jet::HCALIN_TOWERINFO, Jet::HCALOUT_TOWERINFO } )
    {
        tjr -> add_input( GetTowerInput( src , "TOWERINFO_CALIB" ) );
    }
    tjr -> add_algo( HIJETS::GetFJAlgo( 0.2 ), "AntiKt_TowerInfo_HIRecoSeedsRaw_r02" );
    for ( const auto & R : { 0.3 } )
    {
        tjr -> add_algo( HIJETS::GetFJAlgo( R ), Form( "AntiKt_TowerInfo_r0%d", static_cast<int>( R * 10 ) ) );
    }
    tjr -> set_algo_node( "ANTIKT" );
    tjr -> set_input_node( "TOWER" );
    tjr -> Verbosity( 0 );
    se -> registerSubsystem( tjr );

    auto * dtb1 = new DetermineTowerBackground( "DetermineTowerBackground1" );
    dtb1 -> SetBackgroundOutputName( "TowerInfoBackground_Sub1" );
    dtb1 -> set_towerNodePrefix( "TOWERINFO_CALIB" );
    dtb1 -> SetFlow( 0 );
    dtb1 -> SetSeedJetPt( 5.0 );
    dtb1 -> SetSeedJetD( 3.0 );
    dtb1 -> SetSeedType( 0 );
    dtb1 -> SetSeedMaxConst( 3.0 );
    dtb1 -> Verbosity( 0 );
    dtb1 -> UseReweighting( true );
    se -> registerSubsystem( dtb1 );

    auto * casj1 = new CopyAndSubtractJets( "CopyAndSubtractJets" );
    casj1 -> set_towerNodePrefix( "TOWERINFO_CALIB" );
    casj1 -> SetFlowModulation( 0 );
    casj1 -> Verbosity( 0 );
    casj1 -> set_towerinfo( true );
    se -> registerSubsystem( casj1 );

    auto * dtb2 = new DetermineTowerBackground( "DetermineTowerBackground_Sub1" );
    dtb2 -> SetBackgroundOutputName( "TowerInfoBackground_Sub2" );
    dtb2 -> set_towerNodePrefix( "TOWERINFO_CALIB" );
    dtb2 -> SetFlow( 0 );
    dtb2 -> SetSeedJetPt( 7.0 );
    dtb2 -> SetSeedType( 1 );
    dtb2 -> Verbosity( 0 );
    dtb2 -> UseReweighting( true );
    se -> registerSubsystem( dtb2 );

    auto * st1 = new SubtractTowers( "SubtractTowers" );
    st1 -> set_towerNodePrefix( "TOWERINFO_CALIB" );
    st1 -> SetFlowModulation( 0 );
    st1 -> Verbosity( 0 );
    st1 -> set_towerinfo( true );
    se -> registerSubsystem( st1 );

    tjr = new JetReco( "TowerJetReco_Sub1" );
    for ( const auto & src : { Jet::CEMC_TOWERINFO_SUB1 , Jet::HCALIN_TOWERINFO_SUB1, Jet::HCALOUT_TOWERINFO_SUB1 } )
    {
        tjr -> add_input( GetTowerInput( src , "TOWERINFO_CALIB" ) );
    }
    for ( const auto & R : { 0.3 } )
    {
        tjr -> add_algo( HIJETS::GetFJAlgo( R ), Form( "AntiKt_TowerInfo_r0%d_Sub1", static_cast<int>( R * 10 ) ) );
    }
    tjr -> set_algo_node( "ANTIKT" );
    tjr -> set_input_node( "TOWER" );
    tjr -> Verbosity( 0 );
    se -> registerSubsystem( tjr );
    
    // rho must be computed as in the trees the rho eta calibrations were derived
    // from (v007: every kT jet in the acceptance, signed E_T sum); with the
    // default jet |eta| < 1.1 - R the rho, and so the subtracted UE, differs
    auto * trc = new DetermineTowerRho( "DetermineTowerRho_CEMC_Mult" );
    trc -> add_method( TowerRho::Method::MULT, "TowerRho_MULT_CEMC" );
    trc -> add_tower_input( GetTowerInput( Jet::CEMC_TOWERINFO_RETOWER ) );
    trc -> set_jet_abs_eta( 10.0 );
    trc -> set_use_signed_sum( true );
    se -> registerSubsystem( trc );

    trc = new DetermineTowerRho( "DetermineTowerRho_HCALIN_Mult" );
    trc -> add_method( TowerRho::Method::MULT, "TowerRho_MULT_HCALIN" );
    trc -> add_tower_input( GetTowerInput( Jet::HCALIN_TOWERINFO ) );
    trc -> set_jet_abs_eta( 10.0 );
    trc -> set_use_signed_sum( true );
    se -> registerSubsystem( trc );  
    
    trc = new DetermineTowerRho( "DetermineTowerRho_HCALOUT_Mult" );
    trc -> add_method( TowerRho::Method::MULT, "TowerRho_MULT_HCALOUT" );
    trc -> add_tower_input( GetTowerInput( Jet::HCALOUT_TOWERINFO ) );
    trc -> set_jet_abs_eta( 10.0 );
    trc -> set_use_signed_sum( true );
    se -> registerSubsystem( trc );

    const std::string rho_eta_calib_path = RhoEtaCalibLookup::GetCalibPath( run_number, is_scaled ? "scaled" : "" );

    auto * subrho = new SubtractTowersRhov1(  "SubtractTowersRho_CEMC_Mult" );
    subrho -> set_rhoNode("TowerRho_MULT_CEMC");
    subrho -> add_targetTowerNode( "TOWERINFO_CALIB_CEMC_RETOWER" );
    subrho -> set_etaCalib_directPath( rho_eta_calib_path );
    subrho -> set_subSuffix( "MULTSUB" );
    subrho -> set_globalVertexType( GlobalVertex::MBD );
    se -> registerSubsystem( subrho );

    subrho = new SubtractTowersRhov1( "SubtractTowersRho_HCALIN_Mult" );
    subrho -> set_rhoNode("TowerRho_MULT_HCALIN");
    subrho -> add_targetTowerNode( "TOWERINFO_CALIB_HCALIN" );
    subrho -> set_etaCalib_directPath( rho_eta_calib_path );
    subrho -> set_subSuffix( "MULTSUB" );
    subrho -> set_globalVertexType( GlobalVertex::MBD );
    se -> registerSubsystem( subrho );

    subrho = new SubtractTowersRhov1( "SubtractTowersRho_HCALOUT_Mult" );
    subrho -> set_rhoNode("TowerRho_MULT_HCALOUT");
    subrho -> add_targetTowerNode( "TOWERINFO_CALIB_HCALOUT" );
    subrho -> set_etaCalib_directPath( rho_eta_calib_path );
    subrho -> set_subSuffix( "MULTSUB" );
    subrho -> set_globalVertexType( GlobalVertex::MBD );
    se -> registerSubsystem( subrho );

    tjr = new JetReco( "TowerJetReco_Rho" );
    // these are the unsub tower types but have been updated w/ multsub
    for ( const auto & src : { Jet::CEMC_TOWERINFO_RETOWER , Jet::HCALIN_TOWERINFO, Jet::HCALOUT_TOWERINFO } )
    {
        tjr -> add_input( GetTowerInput( src , "MULTSUB_TOWERINFO_CALIB" ) );
    }
    for ( const auto & R : { 0.3 } )
    {
        tjr -> add_algo( HIJETS::GetFJAlgo( R ), Form( "AntiKt_TowerInfo_r0%d_Rho", static_cast<int>( R * 10 ) ) );
    }
    tjr -> set_algo_node( "ANTIKT" );
    tjr -> set_input_node( "TOWER" );
    tjr -> Verbosity( 0 );
    se -> registerSubsystem( tjr );

    // JES calibration (legacy z-vertex + eta dependent TF1s, CDB JES_Calib_Default)
    // for both subtracted jet collections; output keeps the input jet order
    for ( const auto & R : { 0.3 } )
    {
        const int cone = static_cast<int>( R * 10 );
        for ( const std::string & jettype : { "Sub1", "Rho" } )
        {
            auto * jetCalib = new JetCalib( Form( "JetCalib_r%02d_%s", cone, jettype.c_str() ) );
            jetCalib -> set_InputNode( Form( "AntiKt_TowerInfo_r%02d_%s", cone, jettype.c_str() ) );
            jetCalib -> set_OutputNode( Form( "AntiKt_TowerInfo_r%02d_%s_calib", cone, jettype.c_str() ) );
            jetCalib -> set_JetRadius( R );
            jetCalib -> set_UseEMfracCalib( false );
            jetCalib -> set_ApplyZvrtxDependentCalib( true );
            jetCalib -> set_ApplyEtaDependentCalib( true );
            jetCalib -> Verbosity( Enable::VERBOSITY );
            se -> registerSubsystem( jetCalib );
        }
    }
   
    auto * anaout = new AnaTreev1( outfile );
    anaout -> Verbosity( Enable::VERBOSITY );
    anaout -> add_zvrtx_node( "GlobalVertexMap" );
    anaout -> add_cent_node( "CentralityInfo" );
    anaout -> add_mbd_node( "MbdOut" );

    //  anaout -> add_gl1_node( "14001" );

    anaout -> add_event_header( "EventHeader" );
    if ( jetId > 0 ) 
    {
        anaout -> add_phHep_node( "PHHepMCGenEventMap" );
        anaout -> add_truth_jet_node( "AntiKt_Truth_r03" );
    }
    

    anaout -> add_minbias_node( "MinimumBiasInfo" );
    anaout -> add_sub1_jet_node( "AntiKt_TowerInfo_r03_Sub1", "TowerInfoBackground_Sub2" );
    anaout -> add_sub1_jet_calib_node( "AntiKt_TowerInfo_r03_Sub1_calib" );
    anaout -> add_towerbkgd_v2_node( "TowerInfoBackground_Sub2" );
    anaout -> add_rho_jet_node( "AntiKt_TowerInfo_r03_Rho" , "TowerRho_MULT_CEMC", "TowerRho_MULT_HCALIN", "TowerRho_MULT_HCALOUT", "MULTSUB_TOWERINFO_CALIB" );
    anaout -> add_rho_jet_calib_node( "AntiKt_TowerInfo_r03_Rho_calib" );
    for ( const auto & rho_node : { "TowerRho_MULT_CEMC", "TowerRho_MULT_HCALIN", "TowerRho_MULT_HCALOUT" } )
    {
        anaout -> add_rho_nodes( rho_node );
    }
    anaout -> add_jet_node( "AntiKt_TowerInfo_r03" );
    if ( !hijing_tree.empty() )
    {
        // <sub1|rho>_jet_<pythia|hijing>_E and _emfrac
        anaout -> add_hijing_tower_prefix( "TOWERINFO_HIJING" );
    }
    anaout -> add_cemc_node(  "TOWERINFO_CALIB_CEMC_RETOWER" , true );
    anaout -> add_ihcal_node( "TOWERINFO_CALIB_HCALIN" , true );
    anaout -> add_ohcal_node( "TOWERINFO_CALIB_HCALOUT" , true );
  
    se -> registerSubsystem( anaout );
 
    se -> run( nEvents );
    se -> End( );   
    se -> PrintTimer( );

    CDBInterface::instance() -> Print();

    delete se;

    std::cout << "Done4All" << std::endl;

    gSystem -> Exit( 0 );

}

TowerJetInput * GetTowerInput( 
    const Jet::SRC src, 
    const std::string & prefix 
) 
{   
    auto * input = new TowerJetInput( src, prefix );
    input -> set_GlobalVertexType( GlobalVertex::MBD );
    return input;
}

// <tag>/dsts/<sample>/<scaled|unsclaed>/DST_*_pass2-<seg>.root
//   -> <tag>/trees/CALO_TREE_noNoise_hijing31_pass1-<seg>.root,
// the HIJING-only towers pass 2 (condor/sim_pass12.sh) built that DST from
std::string GetHijingTreePath( const std::string & dstfile )
{
    const auto dsts = dstfile.rfind( "/dsts/" );
    const auto dash = dstfile.rfind( '-' );
    if ( dsts == std::string::npos || dash == std::string::npos || dash < dsts )
    {
        return "";
    }
    return dstfile.substr( 0, dsts ) + "/trees/CALO_TREE_noNoise_hijing31_pass1" + dstfile.substr( dash );
}

#endif