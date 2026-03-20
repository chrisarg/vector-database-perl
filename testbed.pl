#!/home/chrisarg/perl5/perlbrew/perls/current/bin/perl

# tests
use v5.40;

use FindBin qw($Bin);
use lib $Bin;
use VectorIO qw(pack_vector_rows write_payload);
use Time::HiRes qw(gettimeofday tv_interval);

use PDL;



PDL::srandom(120);
my $dim=4;
my $count = 5;
my $vectors = random($dim, $count)->float;
my $vector_rows = $vectors->unpdl;
my $vector_dref = $vectors->get_dataref;


say $vectors;

say "@$_" for @$vector_rows;

say "Dataref: ", do {my @x=unpack("f*", $$vector_dref); "@x" };

say float->howbig;


$vectors = pdl([
    [1, 2, 3, 4],
    [5, 6, 7, 8],
    [9, 10, 11, 12],
    [13, 14, 15, 16],
    [17, 18, 19, 20],
]);

my $centers = pdl([1,2,0,-1]);

print $vectors - $centers;

my $vec = pdl([0,2,0,3,4,1,0,2,2,2,1,4]);

my @lists = map { which($vec== $_) } 0 .. 4;



say $_ for @lists;
say $vec;
my $ind = $vec->qsorti;
my $sorted_vals = $vec->index($ind);  
my $changes = $sorted_vals->slice("1:-1") != $sorted_vals->slice("0:-2");
my $offsets = append(pdl([0]), which($changes)+1);
say $offsets;

say $ind;
say pdl(3)