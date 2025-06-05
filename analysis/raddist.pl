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
#$rnn = (4.0217/sqrt(2.) + 4.0217)/2.;
$rnn = 3.;

$rmin = 0.;
$rmax = 20.;
$nbin = 100.;
$rbin = ($rmax-$rmin)/$nbin;

open(IN,"<$fil");

while (<IN>) {
 @dat = split/ +/;
 $ngeom++;
 $it = $dat[1];
 $ee = $dat[2];
 chomp($ee);
 $ee = -$ee/$nat;
 @eelist = (@eelist,$ee);
 $itlist{$ee} = $it;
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


 for ($il=0; $il<$nat; $il++) {
 for ($i2=0; $i2<$nat; $i2++) {
  if ($il != $i2) {
  $rr = sqrt( ($xx[$il]-$xx[$i2])**2 + ($yy[$il]-$yy[$i2])**2 + ($zz[$il]-$zz[$i2])**2 );
   if ($i1 < $i2) {
   $ibin = int( ($rr-$rmin)/$rbin ) + 1;
   if ($ibin < 0) {$ibin = 0;}
   if ($ibin > $nbin) {$ibin = $nbin + 1;}
   $raddist[$ig][$ibin]++;
   $raddistall[$ibin]++;
   }
  }
 }
 }

}

print "Radial dist function\n";
for ($ii=1; $ii<=$nbin; $ii++) { 

printf("% 5i",$ii);
$rtmp = $rmin+$rbin*($ii-.5);
printf("% 15.5f",$rtmp);

printf("% 15.5f",$raddistall[$ii]/($ngeom*$nat*4*$pi*$rbin*$rtmp**2));

#for ($ig=1; $ig<=$ngeom; $ig++) {
#for ($ig=1; $ig<=10; $ig++) {
#$ig2 = $itlist{$eelist[$ig-1]};
#printf("% 15.5f",$raddist[$ig2][$ii]/($nat*4*$pi*$rbin*$rtmp**2));
#}

print "\n";
}
