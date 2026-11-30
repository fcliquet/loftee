=head1 NAME

 LoFProbe

=head1 SYNOPSIS

 vep ... --plugin LoF,... --plugin LoFProbe,/out/probe.tsv

=head1 DESCRIPTION

 Oracle instrument for loftee. For each transcript x allele of a protein-coding
 transcript, writes one TSV line with what the LOFTEE plugin reads from the
 Ensembl API: the variant's coordinates and slice, the transcript geometry
 (exons in transcript order, coding region, cDNA coding start/end), the
 TranscriptVariation positions and numbers, the intron edges, the 9-bp context,
 the alleles, and the cds_start_NF/cds_end_NF attributes. It adds nothing to
 VEP's output. Run without --fork (one writer).

=cut

package LoFProbe;

use strict;
use warnings;

use Bio::EnsEMBL::Variation::Utils::BaseVepPlugin;
use base qw(Bio::EnsEMBL::Variation::Utils::BaseVepPlugin);

my @COLUMNS = qw(
    vf_chrom vf_start vf_end allele_string vf_seq tva_feature_seq
    transcript version tr_chrom strand biotype
    coding_region_start_hash coding_region_end_hash
    coding_region_start coding_region_end cdna_coding_start cdna_coding_end
    cds_start cds_end cdna_start cdna_end exon_number intron_number
    slice_start slice_end context9 exons introns tv_alleles
    cds_start_NF cds_end_NF translateable_len consequences
);

sub feature_types { return ['Transcript']; }

sub get_header_info { return {}; }

sub new {
    my $class = shift;
    my $self = $class->SUPER::new(@_);
    my $path = $self->params->[0] || 'lofprobe.tsv';
    my $new_file = !-s $path;
    open(my $fh, '>>', $path) or die "LoFProbe: cannot open $path: $!\n";
    $fh->autoflush(1);
    print {$fh} join("\t", @COLUMNS), "\n" if $new_file;
    $self->{fh} = $fh;
    return $self;
}

sub _v { return defined $_[0] ? $_[0] : ''; }

sub run {
    my ($self, $tva) = @_;
    my $tv = $tva->transcript_variation;
    my $vf = $tva->variation_feature;
    my $tr = $tv->transcript;
    return {} unless $tr->biotype eq 'protein_coding';

    my @cons = map { $_->SO_term } @{ $tva->get_all_OverlapConsequences };
    my $slice = $vf->feature_Slice;
    my $context = eval { uc($slice->expand(4, 4)->seq) };
    my @exons = map { $_->start . '-' . $_->end } @{ $tr->get_all_Exons };
    my @introns = map {
        my $seq = eval { $_->seq } || '';
        join(':', $_->start, $_->end, $_->length, substr($seq, 0, 2),
             length($seq) >= 2 ? substr($seq, -2) : '')
    } @{ $tr->get_all_Introns };
    my @alleles = map { _v($_->feature_seq) } @{ $tv->get_all_TranscriptVariationAlleles };
    my @nf = map {
        my $a = $tr->get_all_Attributes($_);
        ref($a) eq 'ARRAY' ? scalar(@$a) : (defined $a ? 'scalar' : 'undef')
    } qw(cds_start_NF cds_end_NF);
    my $translateable = eval { length($tr->translateable_seq) };

    print { $self->{fh} } join("\t",
        $vf->seq_region_name, $vf->seq_region_start, $vf->seq_region_end,
        $vf->allele_string, _v($tva->variation_feature_seq), _v($tva->feature_seq),
        $tr->stable_id, _v($tr->version), $tr->seq_region_name, $tr->strand, $tr->biotype,
        _v($tr->{coding_region_start}), _v($tr->{coding_region_end}),
        _v($tr->coding_region_start), _v($tr->coding_region_end),
        _v($tr->cdna_coding_start), _v($tr->cdna_coding_end),
        _v($tv->cds_start), _v($tv->cds_end), _v($tv->cdna_start), _v($tv->cdna_end),
        _v($tv->exon_number), _v($tv->intron_number),
        $slice->start, $slice->end, _v($context),
        join(',', @exons), join(',', @introns), join('/', @alleles),
        @nf, _v($translateable), join('&', @cons)
    ), "\n";
    return {};
}

1;
