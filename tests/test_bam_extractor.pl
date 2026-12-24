#!/usr/bin/env perl
# Regression test of bam-extractor's one-pass extraction (repeated -f/-o, --mateBuffer): its FASTQs must be
# byte-identical to separate two-pass runs, one per target. Run it with "make test" or "make test htslib=1".

use strict ;
use warnings ;
use File::Basename qw(dirname) ;
use File::Compare qw(compare) ;
use File::Temp qw(tempdir) ;

die "usage: $0 HTSLIB(0|1)\n" if ( @ARGV != 1 ) ;
my $htslib = $ARGV[0] ;
my $root = dirname( $0 )."/.." ;
my $extractor = "$root/bam-extractor" ;
my $samtools = "$root/samtools-0.1.19/samtools" ;
my $dir = tempdir( "t1k_test_XXXX", TMPDIR => 1, CLEANUP => 1 ) ;

my $READ_LEN = 100 ;
my @chroms = ( "chr1", "chr2", "chr3", "chr3_alt" ) ;
my %chromRank = map { $chroms[$_] => $_ } 0..$#chroms ;
$chromRank{ "*" } = scalar( @chroms ) ;

# Own generator: perl's rand differs between versions.
my $seed = 11071 ;
sub RandomSeq
{
	my $seq = "" ;
	for ( 1..$_[0] )
	{
		$seed = ( $seed * 1103515245 + 12345 ) % 2147483648 ;
		$seq .= substr( "ACGT", ( $seed >> 16 ) & 3, 1 ) ;
	}
	return $seq ;
}

# target => [ [name, chrom, start, sequence], ... ]
my %genes = (
	"hla" => [ [ "HLA1", "chr1", 50000, RandomSeq( 3000 ) ], [ "HLA2", "chr3", 50000, RandomSeq( 3000 ) ] ],
	"kir" => [ [ "KIR1", "chr2", 50000, RandomSeq( 3000 ) ] ] ) ;
foreach my $t ( keys %genes )
{
	open my $fp, ">", "$dir/$t.fa" or die $! ;
	foreach my $g ( @{ $genes{ $t } } )
	{
		print $fp ">$g->[0] $g->[1] $g->[2] ", $g->[2] + 3000, " +\n$g->[3]\n" ;
	}
	close $fp ;
}
sub GeneRead { my ( $t, $i, $offset ) = @_ ; return substr( $genes{ $t }[$i][3], $offset, $READ_LEN ) ; }

my @records ; # [chrom, pos, SAM line], in the order they were added
sub AddRecord
{
	my ( $name, $flag, $chrom, $pos, $mateChrom, $matePos, $seq, $tag ) = @_ ;
	my $cigar = ( $flag & 4 ) ? "*" : length( $seq )."M" ;
	my $qual = join( "", map { chr( 40 + ( $_ * 7 + $pos + $flag ) % 30 ) } 1..length( $seq ) ) ;
	my @fields = ( $name, $flag, $chrom, $pos, 60, $cigar, $mateChrom, $matePos, 0, $seq, $qual ) ;
	push @fields, $tag if ( defined $tag ) ;
	push @records, [ $chrom, $pos, join( "\t", @fields ) ] ;
}

# Both mates aligned.
sub AddPair
{
	my ( $name, $chrom1, $pos1, $chrom2, $pos2 ) = @_ ;
	AddRecord( $name, 0x1 | 0x20 | 0x40, $chrom1, $pos1, $chrom2, $pos2, RandomSeq( $READ_LEN ) ) ;
	AddRecord( $name, 0x1 | 0x10 | 0x80, $chrom2, $pos2, $chrom1, $pos1, RandomSeq( $READ_LEN ) ) ;
}

# Both primary records at the given places, and a supplementary record of mate 1 on a gene, the only record there.
sub AddSplitPair
{
	my ( $name, $chrom1, $pos1, $chrom2, $pos2, $geneChrom, $genePos ) = @_ ;
	AddPair( $name, $chrom1, $pos1, $chrom2, $pos2 ) ;
	AddRecord( $name, 0x1 | 0x20 | 0x40 | 0x800, $geneChrom, $genePos, $chrom2, $pos2, RandomSeq( $READ_LEN ),
		"SA:Z:$chrom1,$pos1,+,${READ_LEN}M,60,0;" ) ;
}

sub AddUnplacedPair
{
	my ( $name, $seq1, $seq2 ) = @_ ;
	AddRecord( $name, 0x1 | 0x4 | 0x8 | 0x40, "*", 0, "*", 0, $seq1 ) ;
	AddRecord( $name, 0x1 | 0x4 | 0x8 | 0x80, "*", 0, "*", 0, $seq2 ) ;
}

for my $i ( 0..19 )
{
	AddPair( "near_hla_$i", "chr1", 50100 + 40 * $i, "chr1", 50400 + 40 * $i ) ;
	AddPair( "near_kir_$i", "chr2", 49900 + 40 * $i, "chr2", 50200 + 40 * $i ) ; # some start before the gene
	AddPair( "background_$i", "chr2", 1000 + 300 * $i, "chr2", 1300 + 300 * $i ) ;
}
for my $i ( 0..5 )
{
	AddPair( "early_mate_same_chrom_$i", "chr3", 20000 + 5 * $i, "chr3", 50500 + 30 * $i ) ; # beyond the 10 kb window
	AddPair( "early_mate_other_chrom_$i", "chr1", 90000 + 700 * $i, "chr2", 51000 + 30 * $i ) ;
	AddPair( "late_mate_$i", "chr1", 51500 + 30 * $i, "chr3", 90000 ) ;
	AddPair( "both_targets_$i", "chr1", 52000 + 30 * $i, "chr2", 52000 + 30 * $i ) ;
	AddPair( "alt_contig_$i", "chr3", 60000 + 10 * $i, "chr3_alt", 1000 + 10 * $i ) ;
	$records[-1][2] =~ s/\t[ACGT]{$READ_LEN}\t/"\t".GeneRead( "hla", 1, 100 * $i )."\t"/e ;
	AddUnplacedPair( "unplaced_first_$i", GeneRead( "kir", 0, 150 * $i ), RandomSeq( $READ_LEN ) ) ;
	AddUnplacedPair( "unplaced_second_$i", RandomSeq( $READ_LEN ), GeneRead( "hla", 0, 150 * $i ) ) ;
	AddUnplacedPair( "unplaced_background_$i", RandomSeq( $READ_LEN ), RandomSeq( $READ_LEN ) ) ;
}

# Pairs that end at one position: some complete in the first pass, others only from the index. Their output order
# depends on each record's index at that position, which secondary records also count toward.
for my $i ( 0..5 )
{
	AddPair( "tie_first_pass_$i", "chr1", 52500 + 10 * $i, "chr2", 80000 ) ;
	AddRecord( "background_$i", 0x1 | 0x40 | 0x100, "chr2", 80000, "chr2", 1300 + 300 * $i, RandomSeq( $READ_LEN ) ) ;
	AddSplitPair( "tie_indexed_$i", "chr2", 70000 + 2000 * $i, "chr2", 80000, "chr3", 51500 + 10 * $i ) ;
}
AddPair( "overlaps_tie", "chr2", 79950, "chr2", 80200 ) ; # overlaps the region of position 80000, starts before it

# An unmapped mate placed next to its mapped mate.
AddRecord( "unmapped_mate", 0x1 | 0x8 | 0x40, "chr2", 52500, "chr2", 52500, RandomSeq( $READ_LEN ) ) ;
AddRecord( "unmapped_mate", 0x1 | 0x4 | 0x80, "chr2", 52500, "chr2", 52500, RandomSeq( $READ_LEN ) ) ;

my %expectedPairs = ( "hla" => 20 + 6 * 5 + 6 * 2, "kir" => 20 + 6 * 3 + 1 ) ;

sub WriteSam
{
	my ( $file, $recs, $order ) = @_ ;
	open my $fp, ">", $file or die $! ;
	print $fp "\@HD\tVN:1.4\tSO:$order\n" ;
	print $fp "\@SQ\tSN:$_\tLN:200000\n" foreach ( @chroms ) ;
	print $fp "$_->[2]\n" foreach ( @$recs ) ;
	close $fp ;
}

sub Run { system( @_ ) == 0 or die "failed: @_\n" ; }

my @order = sort { $chromRank{ $records[$a][0] } <=> $chromRank{ $records[$b][0] }
	or $records[$a][1] <=> $records[$b][1] or $a <=> $b } 0..$#records ;
mkdir "$dir/$_" foreach ( "indexed", "noindex" ) ;
WriteSam( "$dir/in.sam", [ @records[@order] ], "coordinate" ) ;
foreach my $d ( "indexed", "noindex" )
{
	Run( "$samtools view -bS $dir/in.sam > $dir/$d/in.bam 2>/dev/null" ) ;
}
Run( $samtools, "index", "$dir/indexed/in.bam" ) ;

my $failures = 0 ;
sub Check
{
	my ( $ok, $what ) = @_ ;
	print( ( $ok ? "ok" : "FAILED" ), " - $what\n" ) ;
	++$failures if ( !$ok ) ;
}

# Runs the extractor and returns its log.
sub Extract
{
	my $log = "$dir/log" ;
	Run( "$extractor ".join( " ", @_ )." -t 1 -u 2> $log" ) ;
	open my $fp, "<", $log or die $! ;
	local $/ ;
	return scalar( <$fp> ) ;
}

foreach my $t ( sort keys %genes )
{
	Extract( "-b $dir/indexed/in.bam -f $dir/$t.fa -o $dir/two_pass_$t" ) ;
	open my $fp, "<", "$dir/two_pass_${t}_1.fq" or die $! ;
	my $lines = () = <$fp> ;
	Check( $lines == 4 * $expectedPairs{ $t }, "$t: the two-pass run finds the $expectedPairs{ $t } pairs of the fixture" ) ;
}

sub CheckOnePass
{
	my ( $what, $input, $option ) = @_ ;
	my $log = Extract( "-b $input $option", map { "-f $dir/$_.fa -o $dir/one_pass_$_" } sort keys %genes ) ;
	foreach my $t ( sort keys %genes )
	{
		foreach my $mate ( 1, 2 )
		{
			Check( compare( "$dir/two_pass_${t}_$mate.fq", "$dir/one_pass_${t}_$mate.fq" ) == 0,
				"$what: $t mate $mate is identical to the two-pass run" ) ;
		}
	}
	return $log ;
}

CheckOnePass( "two targets", "$dir/indexed/in.bam", "" ) ;

my $log = CheckOnePass( "--mateBuffer with an index", "$dir/indexed/in.bam", "--mateBuffer" ) ;
if ( $htslib )
{
	Check( $log =~ /[1-9]\d* pairs complete in the first pass; [1-9]\d* more from [1-9]\d* indexed regions/,
		"--mateBuffer with an index: both the first pass and the index complete pairs" ) ;
	Check( $log !~ /reading the file again/, "--mateBuffer with an index: no second pass" ) ;
}
else
{
	Check( $log =~ /reading the file again/, "--mateBuffer in the samtools build: falls back to the second pass" ) ;
}

$log = CheckOnePass( "--mateBuffer without an index", "$dir/noindex/in.bam", "--mateBuffer" ) ;
Check( $log =~ /reading the file again/, "--mateBuffer without an index: falls back to the second pass" ) ;

print( $failures ? "$failures checks failed\n" : "All checks passed\n" ) ;
exit( $failures ? 1 : 0 ) ;
