#!/usr/bin/env perl
use strict;
use warnings;
use Getopt::Long;

my(@FaLenFiles, $FaLenColumn, $collinearity, @gffs, $mode);

GetOptions(
	"FaLenFile:s@"	=>	\@FaLenFiles,
	"l:s@"  =>  \@FaLenFiles,
	"FaLenColumn:i"	=>	\$FaLenColumn,
	"lc:i"	=>	\$FaLenColumn,
	"collinearity:s"	=>	\$collinearity,
	"c:s"	=>	\$collinearity,
	"gff:s@"	=>	\@gffs,
	"g:s@"	=>	\@gffs,
	"mode:s"	=>	\$mode,
	"m:s"	=>	\$mode
);

$FaLenColumn ||= 2;
$FaLenColumn -= 1;
$mode ||= "all";



sub GetFaLen{
	my $FaLenColumn = shift;
	my @files = @_;

	my %FaLen;
	
	for my $file(@files){
		open IN,$file;
		while(<IN>){
			chomp;
			my @l=split/\s+/;
			$FaLen{$l[0]} = $l[$FaLenColumn];
		}
		close(IN);
	}
		
	return \%FaLen;
}

sub Collinearity2PAF{
	my $file = shift;
	my $FaLen = shift;
	my $GFFS = shift;
	my $mode = shift;

#	for my $key(keys %$FaLen){
#		print("$key\n")
#	}

#	for my $key(keys %$GFFS){
#		print"$key\n"
#	}


	open IN,$file;
	my $header;
	for(0..10){$header.=<IN>}
	print($header);

	$/="##";<IN>;$/="\n";
	while(<IN>){
		chomp(my $Alignment = $_);
		$/="##";
		chomp(my $pairs_info = <IN>);
		my @pairs = split(/\n/, $pairs_info);	
		$/="\n";


		my ($qChr, $qChrLen, $tChr, $tChrLen);
		($tChr, $qChr) = ($1, $2) if (split(/\s+/, $Alignment))[-2] =~ /^(\S+)&(\S+)$/ ;
		($qChrLen, $tChrLen)  = ($FaLen->{$qChr}, $FaLen->{$tChr}) ;


		my $strand;
		if( (split(/\s+/, $Alignment))[-1] eq "plus" ){
			$strand = "+";
		}elsif( (split(/\s+/, $Alignment))[-1] eq "minus" ){
			$strand = "-";
		}

		my $e_value = $1 if (split(/\s+/, $Alignment))[4] =~ /e_value=(\S+)/ ;
		

		print("## $Alignment\n");

		my (@block2paf, @pair2paf);

		if( ($mode eq "block") || ($mode eq "all") ){

			my $tSID = (split(/\t/, $pairs[0]))[1];
			my $tEID = (split(/\t/, $pairs[$#pairs]))[1];

			my $qSID = (split(/\t/, $pairs[0]))[2];
			my $qEID = (split(/\t/, $pairs[$#pairs]))[2];


			my $qStart = $GFFS->{$qSID}{"Start"};
			my $qEnd = $GFFS->{$qEID}{"End"};

			my $tStart = $GFFS->{$tSID}{"Start"};
			my $tEnd = $GFFS->{$tEID}{"End"};

			my $qLen = abs($qEnd - $qStart);
			my $tLen = abs($tEnd - $tStart);
			my @order = sort { $a <=> $b } ($qLen, $tLen);

			my $PafMapQ = E2PafMapQ($e_value);

			my $info = "$qSID->$qEID $qLen $tSID->$tEID $tLen";  

			@block2paf = ($qChr, $qChrLen, $qStart, $qEnd, $strand, $tChr, $tChrLen, $tStart, $tEnd, $order[0], $order[1], $PafMapQ, $info);
			print(join("\t", @block2paf)."\n")	
			
		}

		if(($mode eq "pair") || ($mode eq "all")){
			for my $pair(@pairs){
				#print "$pair\n";
				my @l = split(/\t/,$pair);

				my $tStart = $GFFS->{$l[1]}{"Start"};
				my $tEnd = $GFFS->{$l[1]}{"End"};
				my $tStrand = $GFFS->{$l[1]}{"Strand"};

				my $qStart = $GFFS->{$l[2]}{"Start"};
				my $qEnd = $GFFS->{$l[2]}{"End"};
				my $qStrand = $GFFS->{$l[2]}{"Strand"};

				my $pairStrand;

				if ( ($strand eq "+")  && ($qStrand eq $tStrand) ){
					$pairStrand = "+";
				}elsif ( ($strand eq "+")  && ($qStrand ne $tStrand) ){
					$pairStrand = "-";
				}elsif ( ($strand eq "-")  && ($qStrand ne $tStrand) ){
					$pairStrand = "+";
				}elsif ( ($strand eq "-")  && ($qStrand eq $tStrand) ){
					$pairStrand = "-";
				}


				my $PafMapQ = E2PafMapQ($l[3]);


				my $qLen = abs($qEnd - $qStart);
				my $tLen = abs($tEnd - $tStart);
				my @order = sort { $a <=> $b } ($qLen, $tLen);

				my $info =  "$l[1] $qLen $l[2] $tLen";

				@pair2paf = ($qChr, $qChrLen, $qStart, $qEnd, $pairStrand, $tChr, $tChrLen, $tStart, $tEnd, $order[0], $order[1], $PafMapQ, $info);
				print(join("\t", @pair2paf)."\n")
				
			}
		}

	
	}	
	close(IN);
}


sub E2PafMapQ {
	my ($e) = @_;
	my $E_cut = 10;

	return 254 if $e == 0;
	return 255 if ($e >= $E_cut);

    my $log10 = log(10);
    my $val = -10 * (log($e)/$log10);

    if($val > 254){
        return 254;
    }elsif($val < 0){
        return 0;
    }else{
        return int($val + 0.5);
    }
}


sub ReadGffs {
	my @gffs = @_;
	my %GFFS;
	for my $file(@gffs){
		open IN,$file;
		while(<IN>){
			chomp;
			my @l=split;
			next if $l[2] ne "mRNA";
			my $id = $1 if $l[8] =~ /ID=([^;]*)/;
			$GFFS{$id}{"Chr"} = $l[0];
			$GFFS{$id}{"Start"} = $l[3];
			$GFFS{$id}{"End"} = $l[4];
			$GFFS{$id}{"Strand"} = $l[6];
		}
	}
	return \%GFFS;
} 




sub main{
	my %FaLen = %{GetFaLen($FaLenColumn, @FaLenFiles)};
	my %GFFS = %{ReadGffs(@gffs)};
	Collinearity2PAF($collinearity, \%FaLen, \%GFFS, $mode);
	
}


exit main();
