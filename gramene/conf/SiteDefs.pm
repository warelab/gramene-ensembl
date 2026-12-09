package EnsEMBL::Gramene::SiteDefs;
use strict;

# These are the gramene-specific edits to the main Ensembl SiteDefs.pm file
sub update_conf {

  $SiteDefs::ENSEMBL_SERVERNAME             = 'vitis-ensembl.gramene.org';
#  $SiteDefs::ENSEMBL_SERVERNAME             = 'dev.gramene.org';

  $SiteDefs::GRM_SERVERNAME = 'vitis.gramene.org/';

  $SiteDefs::ENSEMBL_MAX_PROCESS_SIZE     = 2000000; 
  $SiteDefs::ENSEMBL_BASE_URL     = $SiteDefs::ENSEMBL_SERVERNAME;
  $SiteDefs::SITE_RELEASE_VERSION = 5; 
  $SiteDefs::SITE_RELEASE_VERSION_EG = 32;
  # metadata DB (ensembl_metadata_subsite108) data_release used by species.html etc.;
  # needed because version 5 is shared with the maize release 56. See
  # modules/EnsEMBL/Web/DBSQL/MetaDataAdaptor.pm
  $SiteDefs::SITE_METADATA_RELEASE_ID = 59;
  #$SiteDefs::ENSEMBL_VERSION = 65;
  $SiteDefs::SITE_RELEASE_DATE    = 'Dec 2026';  #'Dec 2017';
  $SiteDefs::SITE_NAME            = 'GrameneVits';
  $SiteDefs::ENSEMBL_SITETYPE           = 'Ensembl Plants'; #cannot be anyother name, this is a controled term used by division in metadata database
  $SiteDefs::PE_URL             = 'https://plants.ensembl.org';
  $SiteDefs::SITE_FTP         = 'https://ftp.gramene.org/vitis/';
  $SiteDefs::ENSEMBL_PORT       = 89;
  $SiteDefs::ENSEMBL_PROXY_PORT = 80; # Port used for self-referential URLs
  $SiteDefs::ENSEMBL_USER       = 'nobody';#getpwuid($>);          
  $SiteDefs::ENSEMBL_GROUP      = 'nobody';#getgrgid($));           

  $SiteDefs::ENSEMBL_SERVERADMIN            = 'weix@cshl.edu';
  $SiteDefs::ENSEMBL_MAIL_SERVER            = 'localhost';

  $SiteDefs::MAX_PROCESS_SIZE = 2000000;

  $SiteDefs::VCFTOOLS_PERL_LIB    = $SiteDefs::ENSEMBL_SERVERROOT . "/vcftools/src/perl/";
  $SiteDefs::GRAPHIC_TTF_PATH = '/usr/share/fonts/msttcore/';
  $SiteDefs::SPECIES_IMAGE_DIR  = $SiteDefs::ENSEMBL_SERVERROOT . '/gramene-live/gramene/htdocs/i/species/48/';

  $SiteDefs::EG_DIVISION      = 'plants';

  $SiteDefs::HTSLIB_DIR = $SiteDefs::ENSEMBL_SERVERROOT . '/htslib/';

#  @SiteDefs::ENSEMBL_PERL_DIRS =
#      ( $SiteDefs::ENSEMBL_WEBROOT.'/perl',
#        $SiteDefs::ENSEMBL_SERVERROOT.'/eg-web-common/perl',
#        $SiteDefs::ENSEMBL_SERVERROOT.'/eg-web-plants/perl',
#      );

   $SiteDefs::DOCSEARCH_INDEX_DIR = $SiteDefs::ENSEMBL_SERVERROOT.'/eg-web-plants/data/docsearch';

    $SiteDefs::ENA_COLLECTION_ID = 224;

    $SiteDefs::ENA_SAMPLE_SEQ = "MDDCRFETSELQASVMISTPLFTDSWSSCNTANCNGSIKIHDIAGITYVAIPAVSMIQLGNLVGLPVTGDVLFPGLSSDEPLPMVDAAILKLF
SRSFLGGSIPDNSYQAGVALAVEALGFSNDDTSGVLVKECIETATRIVRAPILRSAELANELASVLPARLEIQWYKDRCDASEEQLGYYDFFKRYSLKRDFKVNMSRIRLAKFWDTVIKMVETNEL
GYENEIEMVVDESDAMET";

    $SiteDefs::GXA = 1;

    $SiteDefs::ENSEMBL_HMMER_ENABLED  = 1;


  $SiteDefs::SAMTOOLS_DIR = $SiteDefs::ENSEMBL_SERVERROOT.'/samtools'; 

  $SiteDefs::ENSEMBL_DEBUG_FLAGS             = 24;
  $SiteDefs::ENSEMBL_LONGPROCESS_MINTIME     = 10;

  $SiteDefs::EBEYE_REST_ENDPOINT     = 'https://data.gramene.org/grapevine-ebeye4'; 
  #'https://leffe:8803';

  $SiteDefs::GDPR_VERSION                 = 1;
  $SiteDefs::GDPR_COOKIE_NAME             = 'gdpr';


#'http://data.gramene.org/vitis-ebeye53';
#'http://data.gramene.org/ebeye' . $SiteDefs::SITE_RELEASE_VERSION;

  $SiteDefs::ENSEMBL_TOOLS_PERL_BIN         = '/usr/local/bin/perl';
  $SiteDefs::ENSEMBL_TMP_DIR_BLAST          = $SiteDefs::ENSEMBL_SERVERROOT."/blastqueue";
  $SiteDefs::ENSEMBL_BLASTSCRIPT            = $SiteDefs::ENSEMBL_WEBROOT."/utils/runblast.pl";

#  $SiteDefs::ENSEMBL_BLAT_BIN_PATH          = '/usr/local/ucscblat/blat';
#  $SiteDefs::ENSEMBL_BLAT_TWOBIT_DIR        = '/usr/local/ucscblat/';
  $SiteDefs::ENSEMBL_NCBIBLAST_BIN_PATH     = '/usr/local/ncbi-blast-2.2.30+/bin'; # path to blast executables  
#  $SiteDefs::ENSEMBL_NCBIBLAST_MATRIX       = '/path/to/ncbi-blast/data'; # path to blast matrix files 
  $SiteDefs::ENSEMBL_NCBIBLAST_DATA_PATH_DNA = "/usr/local/blastdb/ncbi_blast/genomic"; # path for the blast DNA index files 
  $SiteDefs::ENSEMBL_NCBIBLAST_DATA_PATH    = "/usr/local/blastdb/ncbi_blast/genes"; # path for the blast index files (other than DNA) 
  $SiteDefs::ENSEMBL_REPEATMASK_BIN_PATH    = '/usr/local/RepeatMasker'; # path to RepeatMasker executable
  $SiteDefs::ASSEMBLY_CONVERTER_BIN_PATH = '/usr/local/bin/CrossMap.py';
  $SiteDefs::ENSEMBL_CHAIN_FILE_DIR       = '/usr/local/ensembl-live/tools_data/assembly_chain';

$SiteDefs::ENSEMBL_VEP_CACHE_DIR              = "/usr/local/ensembl-live/tools_data/vep/";
$SiteDefs::ENSEMBL_VEP_PLUGIN_DATA_DIR        = "/usr/local/ensembl-live/tools_data/vep/Plugins";                       # path to vep plugin data files on the LSF host (or local machine if job running locally) 
 
push @$SiteDefs::ENSEMBL_EXTRA_INC, '/usr/local/ensembl-live/htslib', '/usr/local/src/BioPerl-1.6.924', '/usr/local/ensembl-live/ensembl-io/modules', '/usr/local/ensembl-live/ensembl-funcgen/modules', '/usr/local/ensembl-live/ensembl-variation/modules';

 
$SiteDefs::ENSEMBL_VEP_SCRIPT_DEFAULT_OPTIONS = {                                                 # Default options for command line vep script (keys with value undef get ignored)
    'host'        => 'colden',                                                                       # Database host (defaults to ensembldb.ensembl.org)
    'user'        => 'weix',                                                                       # Defaults to 'anonymous'
    'password'    => 'warelab',                                                                       # Not used by default
    'port'        => 3306,                                                                       # Defaults to 5306
    'fork'        => 4,                                                                           # Enable forking, using 4 forks
  };

  #----------
  # User database
  $SiteDefs::ENSEMBL_USERDB_NAME = 'ensembl_accounts';  #changed to ensembl_accounts lately
  $SiteDefs::ENSEMBL_USERDB_USER = 'gramene_web';
  $SiteDefs::ENSEMBL_USERDB_HOST = 'colden.cshl.edu';
  $SiteDefs::ENSEMBL_USERDB_PORT =  3306;
  $SiteDefs::ENSEMBL_USERDB_PASS = 'gram3n3';

  #----------
  # Logging
  $SiteDefs::ENSEMBL_LOGDIR = $SiteDefs::ENSEMBL_SERVERROOT . "/logs";
  $SiteDefs::ENSEMBL_PIDFILE   = $SiteDefs::ENSEMBL_LOGDIR . "/httpd.pid";
  $SiteDefs::ENSEMBL_ERRORLOG  = $SiteDefs::ENSEMBL_LOGDIR . "/error.log";
  $SiteDefs::ENSEMBL_CUSTOMLOG = $SiteDefs::ENSEMBL_LOGDIR . "/access.log combined";
#our $ENSEMBL_LOGDIR               = defer { "$ENSEMBL_SYS_DIR/logs/$ENSEMBL_SERVER_SIGNATURE" };              # Path for log files
#our $ENSEMBL_PIDFILE              = defer { "$ENSEMBL_LOGDIR/httpd.pid" };                                    # httpd process id
#our $ENSEMBL_ERRORLOG             = defer { "$ENSEMBL_LOGDIR/error_log" };                                    # Error log file
#our $ENSEMBL_CUSTOMLOG            = defer { "$ENSEMBL_LOGDIR/access_log ensembl_extended" };    


  #----------
  # Mart/Blast
  $SiteDefs::ENSEMBL_BLAST_ENABLED = 1; # Creates header link for blast
  $SiteDefs::ENSEMBL_MART_ENABLED = 0; # And mart

  $SiteDefs::ENSEMBL_VEP_ENABLED    = 0;
  $SiteDefs::ENSEMBL_AC_ENABLED     = 0;

  push @SiteDefs::ENSEMBL_HTDOCS_DIRS, # Needed due to EG plugin
    $SiteDefs::ENSEMBL_SERVERROOT.'/biomart-perl/htdocs';


  $SiteDefs::NCBIBLAST_REST_ENDPOINT = 'http://squam:2502'; 

  #GeoLiteCity database file
  $SiteDefs::GEOCITY_DAT = $SiteDefs::ENSEMBL_SERVERROOT.'/geocity/GeoLiteCity.dat';

  $SiteDefs::ENSEMBL_TOOLS_LIST = [
    'Blast'             => 'BLAST/BLAT',
  ];

  #----------
  # Species stuff

  $SiteDefs::ENSEMBL_PRIMARY_SPECIES    = 'vitis_vinifera'; # Default
  $SiteDefs::ENSEMBL_SECONDARY_SPECIES  = 'arabidopsis_thaliana';

  $SiteDefs::PRODUCTION_NAMES           = [];
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_cabsauvignon';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_carmenere';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_chardonnay'; 
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_merlot';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_flamepac';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_syldvit3351';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_concord10x';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_sylc12';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_zinfandel';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_vinifera';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_viniferapn40024'; 
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_viniferat2t';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_corinthseedless';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_corinthseeded';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_cabfranc';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_nebbiolo';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_riesling';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_arizonica';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_rotundifolia';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_acerifolia';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_aestivalis';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_berlanderi';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_girdiana';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_malbecmagdeleine';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_malbecprunelard';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_monticola';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_mustangensis';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_riparia';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_rupestris';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_sylvs1';
  #push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_tempranilloalbillo';
  #push @{$SiteDefs::PRODUCTION_NAMES}, 'vitis_tempranillobenedicto';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'arabidopsis_thaliana';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'chlamydomonas_reinhardtii';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'sorghum_bicolor';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'zea_maysb73v4';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'zea_maysb73';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'selaginella_moellendorffii';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'drosophila_melanogaster';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'oryza_sativa';
  push @{$SiteDefs::PRODUCTION_NAMES}, 'solanum_lycopersicum';

}

1;
