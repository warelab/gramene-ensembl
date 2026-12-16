package EnsEMBL::Gramene::SiteDefs;
use strict;

# These are the gramene-specific edits to the main Ensembl SiteDefs.pm file
sub update_conf {

  $SiteDefs::ENSEMBL_SERVERNAME             = 'maize-pangenome-ensembl.gramene.org';

  $SiteDefs::GRM_SERVERNAME = 'maize-pangenome.gramene.org';
	#'dev.gramene.org/maize/v5/';

  $SiteDefs::ENSEMBL_MAX_PROCESS_SIZE     = 4000000; 
  $SiteDefs::ENSEMBL_BASE_URL     = $SiteDefs::ENSEMBL_SERVERNAME;
  $SiteDefs::SITE_RELEASE_VERSION = 5; 
  $SiteDefs::SITE_RELEASE_VERSION_EG = 32;
  $SiteDefs::SITE_RELEASE_DATE    = 'Mar 2025';
  $SiteDefs::SITE_NAME            = 'Maize PanGenome';
  $SiteDefs::SITE_FTP             = 'https://ftp.gramene.org/maize';
  $SiteDefs::ENSEMBL_SITETYPE     = 'EnsemblPlants';
  $SiteDefs::GRAMENE_FTP_URL	  = 'https://ftp.gramene.org/maize';
  $SiteDefs::PE_URL             = 'http://plants.ensembl.org';
  $SiteDefs::ENSEMBL_PORT       = 8888;
  $SiteDefs::ENSEMBL_PROXY_PORT = 80; # Port used for self-referential URLs
  $SiteDefs::ENSEMBL_USER       = 'nobody';#getpwuid($>);          
  $SiteDefs::ENSEMBL_GROUP      = 'nobody';#getgrgid($));           

  $SiteDefs::ENSEMBL_SERVERADMIN            = 'weix@cshl.edu';
  $SiteDefs::ENSEMBL_MAIL_SERVER            = 'localhost';

  $SiteDefs::MAX_PROCESS_SIZE = 2000000;

  $SiteDefs::VCFTOOLS_PERL_LIB    = $SiteDefs::ENSEMBL_SERVERROOT . "/vcftools/src/perl/";

  $SiteDefs::GRAPHIC_TTF_PATH = '/usr/share/fonts/msttcorefonts/';

  $SiteDefs::SPECIES_IMAGE_DIR  = $SiteDefs::ENSEMBL_SERVERROOT . '/gramene-live/gramene/htdocs/i/species/48/';

# start of copy of eg plants

  $SiteDefs::EG_DIVISION      = 'plants';

    @SiteDefs::ENSEMBL_PERL_DIRS =
      ( $SiteDefs::ENSEMBL_WEBROOT.'/perl',
        $SiteDefs::ENSEMBL_SERVERROOT.'/eg-web-common/perl',
        $SiteDefs::ENSEMBL_SERVERROOT.'/eg-web-plants/perl',
      );


    $SiteDefs::DOCSEARCH_INDEX_DIR = $SiteDefs::ENSEMBL_SERVERROOT.'/eg-web-plants/data/docsearch';

    $SiteDefs::ENA_COLLECTION_ID = 224;

    $SiteDefs::ENA_SAMPLE_SEQ = "MDDCRFETSELQASVMISTPLFTDSWSSCNTANCNGSIKIHDIAGITYVAIPAVSMIQLGNLVGLPVTGDVLFPGLSSDEPLPMVDAAILKLFLQLKIKEGLELELLGKKLVVITGHSTGGALAAFTALWLLSQSSPPSFRVFCITFGSPLLGNQSLSTSISRSRLAHNFCHVVSIHDLVPRSSNEQFWPFGTYLFCSDKGGVCLDNAGSVRLMFNILNTTATQNTEEHQRYGHYVFTLSHMFLKSRSFLGGSIPDNSYQAGVALAVEALGFSNDDTSGVLVKECIETATRIVRAPILRSAELANELASVLPARLEIQWYKDRCDASEEQLGYYDFFKRYSLKRDFKVNMSRIRLAKFWDTVIKMVETNELPFDFHLGKKWIYASQFYQLLAEPLDIANFYKNRDIKTGGHYLEGNRPKRYEVIDKWQKGVKVPEECVRSRYASTTQDTCFWAKLEQAKEWLDEARKESSDPQRRSLLREKIVPFESYANTLVTKKEVSLDVKAKNSSYSVWEANLKEFKCKMGYENEIEMVVDESDAMET";

    $SiteDefs::GXA = 1;

    $SiteDefs::ENSEMBL_HMMER_ENABLED  = 1;

#end of eg-plant conf

  $SiteDefs::SAMTOOLS_DIR = $SiteDefs::ENSEMBL_SERVERROOT.'/samtools'; 

  $SiteDefs::ENSEMBL_DEBUG_FLAGS             = 24;
  $SiteDefs::ENSEMBL_LONGPROCESS_MINTIME     = 10;

  $SiteDefs::NCBIBLAST_REST_ENDPOINT = 'http://squam:2502'; #http://brie:5202';
  $SiteDefs::EBEYE_REST_ENDPOINT = 'https://data.gramene.org/maize-ebeye5';

  $SiteDefs::NCBIBLAST_REST_ENDPOINT = 'http://brie:5202';
###############################################################################
# this section copied over from ensembl-webcode/conf/SiteDef.pm
## GDPR variables
## Some variables are assigned null for external users to override
###############################################################################
  
  $SiteDefs::GDPR_VERSION                 = 1;
  $SiteDefs::GDPR_COOKIE_NAME             = 'gdpr';

  $SiteDefs::ENSEMBL_TOOLS_PERL_BIN         = '/usr/local/bin/perl';
  $SiteDefs::ENSEMBL_TMP_DIR_BLAST          = $SiteDefs::ENSEMBL_SERVERROOT."/blastqueue";
  $SiteDefs::ENSEMBL_BLASTSCRIPT            = $SiteDefs::ENSEMBL_WEBROOT."/utils/runblast.pl";

  $SiteDefs::ASSEMBLY_CONVERTER_BIN_PATH = '/usr/local/bin/CrossMap.py';
  $SiteDefs::ENSEMBL_CHAIN_FILE_DIR       = '/usr/local/ensembl-live/tools_data/assembly_chain';

  $SiteDefs::ENSEMBL_VEP_CACHE_DIR              = "/usr/local/ensembl-live/tools_data/vep/";
  $SiteDefs::ENSEMBL_VEP_PLUGIN_DATA_DIR        = "/usr/local/ensembl-live/tools_data/vep/Plugins";                       # path to vep plugin data files on the LSF host (or local machine if job running locally) 

  push @$SiteDefs::ENSEMBL_EXTRA_INC, '/usr/local/ensembl-live/htslib', '/usr/local/BioPerl-1.6.922';

  $SiteDefs::ENSEMBL_VEP_SCRIPT_DEFAULT_OPTIONS = {                                                 # Default options for command line vep script (keys with value undef get ignored)
    'host'        => 'cabot',                                                                       # Database host (defaults to ensembldb.ensembl.org)
    # 'user' and 'password' are set in the gramene-private plugin
    'port'        => 3306,                                                                       # Defaults to 5306
    'fork'        => 4,                                                                           # Enable forking, using 4 forks
  };

  #----------
  # User database
  $SiteDefs::ENSEMBL_USERDB_NAME = 'ensembl_accounts';  #changed to ensembl_accounts lately
  # ENSEMBL_USERDB_USER is set in the gramene-private plugin
  $SiteDefs::ENSEMBL_USERDB_HOST = 'cabot.cshl.edu';
  $SiteDefs::ENSEMBL_USERDB_PORT =  3306;
  # ENSEMBL_USERDB_PASS is set in the gramene-private plugin

  #----------
  # Logging
  $SiteDefs::ENSEMBL_LOGDIR = $SiteDefs::ENSEMBL_SERVERROOT."/logs";
  $SiteDefs::ENSEMBL_PIDFILE   = "$SiteDefs::ENSEMBL_LOGDIR/httpd.pid";
  $SiteDefs::ENSEMBL_ERRORLOG  = "$SiteDefs::ENSEMBL_LOGDIR/error.log";
  $SiteDefs::ENSEMBL_CUSTOMLOG = "$SiteDefs::ENSEMBL_LOGDIR/access.log combined";

  #----------
  # Mart/Blast
  $SiteDefs::ENSEMBL_BLAST_ENABLED = 1; # Creates header link for blast
  $SiteDefs::ENSEMBL_MART_ENABLED = 0; # And mart
  $SiteDefs::ENSEMBL_VEP_ENABLED    = 0;
  $SiteDefs::ENSEMBL_AC_ENABLED     = 0;

  push @SiteDefs::ENSEMBL_HTDOCS_DIRS; # Needed due to EG plugin

  #----------
  # Temp files
  #$SiteDefs::ENSEMBL_TMP_URL = "/ens-tmp";

  #----------
  #GeoLiteCity database file
  $SiteDefs::GEOCITY_DAT = $SiteDefs::ENSEMBL_SERVERROOT.'/geocity/GeoLiteCity.dat';

  #----------
  # Species stuff

  $SiteDefs::ENSEMBL_PRIMARY_SPECIES    = 'Zea_maysb73'; # Default
  $SiteDefs::ENSEMBL_SECONDARY_SPECIES  = 'Zea_maysnc350';

$SiteDefs::PRODUCTION_NAMES = [sort qw(
  zea_maysb73
  zea_maysb73ab10
  zea_maysnc350
  zea_mayscml247
  zea_mayscml333
  zea_mayscml52
  zea_mayski11
  zea_mayski3
  zea_maysky21
  zea_maysm162w
  zea_maysms71
  zea_maysb97
  zea_mayscml103
  zea_mayscml228
  zea_mayscml277
  zea_mayscml322
  zea_mayscml69 
  zea_mayshp301 
  zea_maysil14h
  zea_maysm37w 
  zea_maysmo18w
  zea_maysnc358
  zea_maysoh43
  zea_maysoh7b
  zea_maysp39
  zea_maystx303
  zea_maystzi8 
  zea_maysdk105
  zea_maysep1
  zea_maysf7
  zea_mayspe0075
  zea_maysa188
  zea_maysmo17
  zea_maysph207
  zea_maysw22
  zea_maysti11
  zea_maysb73v4
  zea_maysb73v3
  sorghum_bicolor
  oryza_sativa
  arabidopsis_thaliana
  vitis_vinifera
  chlamydomonas_reinhardtii
  selaginella_moellendorffii
  drosophila_melanogaster
),

qw(
zea_maysa632
zea_mayschang72
zea_maysdan340
zea_mayshuangzaosi
zea_maysjing724
zea_maysjing92
zea_mayss37
zea_maysxu178
zea_maysye478
zea_mayszheng58
zea_diploperennisgigi
zea_diploperennismomo
zea_mayshuehuetenagensisrimhu001
zea_nicaraguensispi615697
zea_maysparviglumistil01
zea_maysparviglumistil11
zea_maysmexicanatil18
zea_maysmexicanatil25
)
];

  $SiteDefs::ENSEMBL_TOOLS_LIST = [
    'Blast'             => 'BLAST/BLAT',
  ];
}

1;
