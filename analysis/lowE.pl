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

#Consider two energies to be equal if they agree to at least this many 
#digits after the decimal
$precision = 100000;  # this means 5 digits
$eemin = 10000;
$rnn = (4.0217/sqrt(2.) + 4.0217)/2.;

open(IN,"<$fil");

while (<IN>) {
 @dat = split/ +/;
 $it = $dat[1];
 $ee = $dat[2];
 chomp($ee);
 $e2 = $ee*$precision - 0.5;
 $e2 = int($e2);
 $e2 = $e2/$precision;
 $eefreq{$e2}++;
 if ($eefreq{$e2} == 1) {@eelist = (@eelist,$e2);}
 if ($ee < $eemin) {
  $eemin = $ee;
  $itmin = $it;
  for ($il=0; $il<$nat; $il++) {
   $geomsave[$il] = <IN>;
  }
 } else {
  for ($il=0; $il<$nat; $il++) {
   <IN>;
  }
 }
}

@eelist = reverse sort @eelist;

print "MinE = $eemin \nGeom number: $itmin\n";
print "\n";
print "Cartesians: \n @geomsave";
print "\n";
print "Atom-atom distances: \n";
for ($il=0; $il<$nat; $il++) {
 @dat = split/ +/,@geomsave[$il];
 $xx[$il] = $dat[3];
 $yy[$il] = $dat[4];
 $zz[$il] = $dat[5];
}
for ($i1=0; $i1<$nat; $i1++) {
$cnthis = 0;
for ($i2=0; $i2<$nat; $i2++) {
 if ($i1 != $i2) {
 $rr = sqrt( ($xx[$i1]-$xx[$i2])**2 + ($yy[$i1]-$yy[$i2])**2 + ($zz[$i1]-$zz[$i2])**2 );
 if ($i1 < $i2 && $rr < 3.0) {print " ".($i1+1)." ".($i2+1)." $rr \n";}
 if ($rr < $rnn) { $cnthis++; }
 }
}
$cn[$cnthis]++;
if ($cnmax < $cnthis) {$cnmax = $cnthis};
}

print "\n";
print "Coordination numbers:\n";
for ($i1=0; $i1<=$cnmax; $i1++) {
($cn[$i1] <= 0 ) || print "$i1 $cn[$i1] \n";
}

print "\n";
print "Distribution of energies\n";
foreach $e (@eelist) {
$i++;
print "$i $e $eefreq{$e}\n";
}


