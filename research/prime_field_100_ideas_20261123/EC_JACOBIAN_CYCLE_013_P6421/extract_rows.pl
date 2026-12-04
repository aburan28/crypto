#!/usr/bin/env perl
use strict;
use warnings;

@ARGV == 1 or die "usage: extract_rows.pl producer-stdout\n";
open my $in, '<', $ARGV[0] or die "$ARGV[0]: $!";
my (@candidates, @accepted);
while (my $line = <$in>) {
    next unless $line =~ /^candidate trial=(\d+) a=(\d+) b=(\d+) status=(\w+)/;
    my ($trial, $a, $b, $status) = ($1, $2, $3, $4);
    $trial == @candidates or die "missing/out-of-order trial $trial\n";
    push @candidates, "[$trial,$a,$b]";
    next unless $status eq 'accepted';
    $line =~ /^candidate trial=\d+ a=\d+ b=\d+ status=accepted source=\((\d+), (\d+)\) p1=\((\d+), (\d+)\) p2=\((\d+), (\d+)\) h1=\((\d+), (\d+)\) h2=\((\d+), (\d+)\)/
        or die "malformed accepted row at trial $trial\n";
    push @accepted, "[$trial,$a,$b,$1,$2,$3,$4,$5,$6,$7,$8,$9,$10]";
}
@candidates == 64 or die "expected 64 candidates, got " . @candidates . "\n";
@accepted == 35 or die "expected 35 accepted, got " . @accepted . "\n";
print 'candidates=[', join(',', @candidates), "];\n";
print 'accepted=[', join(',', @accepted), "];\n";
