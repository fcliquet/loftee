#!/usr/bin/env perl
# GERP oracle: for each interval on stdin (chrom, a, b, tab-separated), print
# what LOFTEE's get_interval_gerp returns (gerp_dist.pl:70-79, the grch38
# branch, verbatim), next to the exact base-level sum and diagnostics, so the
# summary behaviour can be pinned down (zoom levels, reversed intervals).
#
# Run inside ensemblorg/ensembl-vep:release_115.0:
#   perl gerp_probe.pl /data/gerp.bw < intervals.tsv > out.tsv
use strict;
use warnings;
no warnings 'uninitialized';    # upstream multiplies binMean(undef) when a region has no data
use Bio::DB::BigWig 'binMean';

my $bw_file = shift or die "usage: gerp_probe.pl GERP.bw < intervals.tsv\n";

# Verbatim from LOFTEE grch38 gerp_dist.pl:70-79 (opens the file each call).
sub get_interval_gerp {
    my ($chrom, $a, $b, $bigwig_file) = @_[0..3];
    my $wig = Bio::DB::BigWig->new(-bigwig=>$bigwig_file);
    my @feats = $wig->features(-type=>'summary', -seq_id=>$chrom, -start=>$a, -end=>$b);
    my $total = 0;
    for my $c (@feats) {
        $total += $c->length * binMean($c->score());
    }
    return ($total);
}

my $wig = Bio::DB::BigWig->new(-bigwig => $bw_file);

# Exact sum over 1-based closed [lo, hi], from the raw records.
sub exact {
    my ($chrom, $lo, $hi) = @_;
    my @raw = $wig->features(-type => 'region', -seq_id => $chrom, -start => $lo, -end => $hi);
    my ($sum, $covered) = (0, 0);
    for my $r (@raw) {
        my $s = $r->start > $lo ? $r->start : $lo;
        my $e = $r->end < $hi ? $r->end : $hi;
        next if $e < $s;
        $sum += ($e - $s + 1) * $r->score;
        $covered += $e - $s + 1;
    }
    return ($sum, $covered, scalar @raw);
}

print join("\t", qw(chrom a b loftee n_feats feat_start feat_end feat_length
                    mean valid_count exact_sum covered n_raw)), "\n";
while (my $line = <STDIN>) {
    chomp $line;
    next if $line =~ /^\s*(#|$)/;
    my ($chrom, $a, $b) = split /\t/, $line;
    my $loftee = get_interval_gerp($chrom, $a, $b, $bw_file);
    my @feats = $wig->features(-type => 'summary', -seq_id => $chrom, -start => $a, -end => $b);
    my ($fs, $fe, $fl, $mean, $valid) = ('NA') x 5;
    if (@feats) {
        my $c = $feats[0];
        ($fs, $fe, $fl) = ($c->start, $c->end, $c->length);
        if (defined $c->score()) {
            $mean = binMean($c->score());
            $valid = $c->score()->{validCount};
        }
    }
    my ($lo, $hi) = $a <= $b ? ($a, $b) : ($b, $a);
    my ($sum, $covered, $nraw) = exact($chrom, $lo, $hi);
    print join("\t", $chrom, $a, $b, $loftee, scalar(@feats), $fs, $fe, $fl,
               $mean, $valid, $sum, $covered, $nraw), "\n";
}
