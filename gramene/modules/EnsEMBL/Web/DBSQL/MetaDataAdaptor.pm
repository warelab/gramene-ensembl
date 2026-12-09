=head1 LICENSE

Copyright [2009-2022] EMBL-European Bioinformatics Institute

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

     http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.

=cut

package EnsEMBL::Web::DBSQL::MetaDataAdaptor;

### Gramene: choose the metadata data_release by id when SiteDefs sets one.
### eg-web-common looks the release up by ensembl_genomes_version
### (SITE_RELEASE_VERSION), but in ensembl_metadata_subsite108 several sites share
### version numbers: version 5 is both data_release 56 (maize) and 59 (grape), and
### the lookup returns the first row, 56. Set $SiteDefs::SITE_METADATA_RELEASE_ID
### to the grape release (59) to use it; unset, the original lookup is used.

use strict;
use warnings;

sub genome_info_adaptor {
  my $self = shift;
  return unless $self->mdba;

  unless ($self->{genome_info_adaptor}) {
    my $gdba = $self->mdba->get_GenomeInfoAdaptor();
    my $dra  = $self->mdba->get_DataReleaseInfoAdaptor;
    my $release;

    if (my $release_id = $SiteDefs::SITE_METADATA_RELEASE_ID) {
      $release = $dra->fetch_by_dbID($release_id);
      warn "Warning: metadata data_release $release_id (SITE_METADATA_RELEASE_ID) not found; using ensembl_genomes_version $SiteDefs::SITE_RELEASE_VERSION\n" unless $release;
    }

    $release ||= $dra->fetch_by_ensembl_genomes_release($SiteDefs::SITE_RELEASE_VERSION);
    $gdba->data_release($release);
    $self->{genome_info_adaptor} = $gdba;
  }

  return $self->{genome_info_adaptor};
}

1;
