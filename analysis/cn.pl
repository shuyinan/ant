#!/usr/local/bin/perl

if ($#ARGV != 1) {
print "usage:  minE.pl FILE.20 NATOM\n";
print "FILE.20 = Unit 20 output filename\n";
print "NATOM = Number of atoms in the cluster\n";
die;
}

# reads fort.20
$fil = $ARGV[0];
# number of atoms
$nat = $ARGV[1];

$pi = 3.14159265358979;

#Consider two energies to be equal if they agree to at least this many 
#digits after the decimal
$precision = 100000;  # this means 5 digits
$eemin = 10000;
$rnn = (4.0217/sqrt(2.) + 4.0217)/2.;
#$rnn = 3.;
$cnmin = 1000; # some big number, will be updated by code
$rcut= 5.;

open(IN,"<$fil");

while (<IN>) {
 @dat = split/ +/;
 $ngeom++;
 $it = $dat[1];
 $ee = $dat[2];
 chomp($ee);
 $ee = -$ee/$nat;
 @eelist = (@eelist,$ee);
 $itlist{$ee} = $ngeom;
 for ($il=0; $il<$nat; $il++) { $geomsave[$il][$ngeom] = <IN>; }
}

@eelist = reverse sort @eelist;

for ($ig=1; $ig<=$ngeom; $ig++) {
for ($il=0; $il<$nat; $il++) {
 @dat = split/ +/,$geomsave[$il][$ig];
 $xx[$il] = $dat[3];
 $yy[$il] = $dat[4];
 $zz[$il] = $dat[5];
}

$diameter[$ig] = 0;
for ($il=0; $il<$nat; $il++) {
$cnthis = 0;
$r1 = sqrt( $xx[$il]**2 + $yy[$il]**2 + $zz[$il]**2 );
for ($i2=0; $i2<$nat; $i2++) {
 if ($il != $i2) {
 $rr = sqrt( ($xx[$il]-$xx[$i2])**2 + ($yy[$il]-$yy[$i2])**2 + ($zz[$il]-$zz[$i2])**2 );
 if ($rr < $rnn) { $cnthis++; }
 if ($rr > $diameter[$ig]) { $diameter[$ig] = $rr; }
 }
}
$cn[$ig][$cnthis]++;
if ($r1 <= $rcut) {
  $cni[$ig][$cnthis]++;
  $nint[$ig]++;
}
if ($cnmax < $cnthis) {$cnmax = $cnthis};
if ($cnmin > $cnthis) {$cnmin = $cnthis};
}

}

print " Cutoff neighbor distance = $rnn\n Interior atoms have CoM distance < $rcut\n\n";
print "   # ";
print "     E/atom(eV)";
print "          D(A) ";
print "          <CN> ";
print "     Nint ";
print "       <CN>int ";
for ($ii=$cnmin; $ii<=$cnmax; $ii++) { printf("% 5i",$ii);}
print "\n";

for ($ig=1; $ig<=$ngeom; $ig++) {
$ig2 = $itlist{$eelist[$ig-1]};
printf("% 5i",$ig2);
printf("% 15.5f",$eelist[$ig-1]);
$cntmp = 0;
$cnitmp = 0;
printf("% 15.5f",$diameter[$ig2]);
for ($ii=$cnmin; $ii<=$cnmax; $ii++) { $cntmp+=$ii*$cn[$ig2][$ii]; }
for ($ii=$cnmin; $ii<=$cnmax; $ii++) { $cnitmp+=$ii*$cni[$ig2][$ii]; }
printf("% 15.5f",$cntmp/$nat);
printf("% 10i",$nint[$ig2]);
printf("% 15.5f",$cnitmp/$nint[$ig2]);
for ($ii=$cnmin; $ii<=$cnmax; $ii++) { printf("% 5i",$cn[$ig2][$ii]);}
print "\n";
}
print "\n";

