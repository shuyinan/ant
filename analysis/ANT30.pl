#!/usr/local/bin/perl

if ($#ARGV == -1) {
open(IN,"<fort.30");
} else {
open(IN,"<$ARGV[0]");
}

foreach $line (<IN>) {
 chomp($line);
 @dat = split/ +/,$line;
 $surf = $dat[2];
 $arra = $dat[3];
 $v = $dat[14];
 $j = $dat[15];
 $v = int($v+0.5);
 if ($v < 0) {$v = 0;}
 $j = int($j+0.5);
 if ($j < 0) {$j = 0;}

 $eint[$arra][$surf] += $dat[11];
 $vv[$arra][$surf] += $v;
 $jj[$arra][$surf] += $j;
 $n[$arra][$surf]++;
 $n[0][0]++;
}

print " Total trajs = $n[0][0]\n\n";
print " Surf  Arr      Prob      Eint        xv        xj \n";
for $i (1 .. 3) {
for $j (1 .. 2) {
 if ($n[$i][$j] != 0) {
 printf("% 5i",$j);
 printf("% 5i",$i);
 printf("% 10.5f",$n[$i][$j]/$n[0][0]);
 printf("% 10.5f",$eint[$i][$j]/$n[$i][$j]);
 printf("% 10.5f",$vv[$i][$j]/$n[$i][$j]);
 printf("% 10.5f",$jj[$i][$j]/$n[$i][$j]);
 print "\n";
}
}
}
