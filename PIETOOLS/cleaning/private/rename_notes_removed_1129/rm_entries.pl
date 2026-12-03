# perl rm_entries.pl ROOT check|apply < files
# Removes from each file (path relative to ROOT) the rename log entries, matched exactly:
#   sop  "% MMP, 11/28/2026: _sop dropped ..." + its one continuation line
#   cop  "% MMP, 11/27/2026: copvar, cdopvar renamed ..." + its one continuation line
#   mop  "% MMP, 09/25/2026: Renamed the container classes mopvar -> copvar and" + the
#        continuation lines indented "%" + 18 spaces
# Line endings are kept byte for byte. Prints per-file and total counts.
use strict; use warnings;
my ($root, $mode) = @ARGV;
my $SOP_S = '% MMP, 11/28/2026: _sop dropped from the names of the executives, LPI';
my $SOP_C = '%   and settings functions (2025 names where they exist); names only.';
my $COP_S = '% MMP, 11/27/2026: copvar, cdopvar renamed opvar, dopvar, with the';
my %COP_C = ('%   functions of the rename table; names only.' => 1,
             '%                   functions of the rename table; names only.' => 1);
my $MOP_S = '% MMP, 09/25/2026: Renamed the container classes mopvar -> copvar and';
my %tot = (sop => 0, cop => 0, mop => 0, lines => 0, files => 0);
while (my $f = <STDIN>) {
    $f =~ s/\r?\n$//;  next unless length $f;
    my $p = "$root/$f";
    open(my $h, '<:raw', $p) or die "cannot read $p";
    my @L = split /(?<=\n)/, do { local $/; <$h> };  close $h;
    my @t = map { (my $x = $_) =~ s/\r?\n$//; $x =~ s/\s+$//; $x } @L;
    my %rm;  my %n = (sop => 0, cop => 0, mop => 0);
    for (my $i = 0; $i < @t; $i++) {
        if ($t[$i] eq $SOP_S && $i+1 < @t && $t[$i+1] eq $SOP_C) {
            $rm{$i} = $rm{$i+1} = 1;  $n{sop}++;
        } elsif ($t[$i] eq $COP_S && $i+1 < @t && $COP_C{$t[$i+1]}) {
            $rm{$i} = $rm{$i+1} = 1;  $n{cop}++;
        } elsif ($t[$i] eq $MOP_S) {
            $rm{$i} = 1;  my $j = $i + 1;
            while ($j < @t && $t[$j] =~ /^% {18}\S/) { $rm{$j} = 1; $j++ }
            $n{mop}++;
        }
    }
    my $k = scalar keys %rm;
    next unless $k;
    printf "%-95s sop %d cop %d mop %d lines %d\n", $f, $n{sop}, $n{cop}, $n{mop}, $k;
    $tot{$_} += $n{$_} for qw(sop cop mop);  $tot{lines} += $k;  $tot{files}++;
    if ($mode eq 'apply') {
        open(my $o, '>:raw', $p) or die "cannot write $p";
        print $o @L[grep { !$rm{$_} } 0..$#L];  close $o;
    }
}
printf "TOTAL files %d: sop %d, cop %d, mop %d entries; %d lines (%s)\n",
    $tot{files}, $tot{sop}, $tot{cop}, $tot{mop}, $tot{lines}, $mode;
