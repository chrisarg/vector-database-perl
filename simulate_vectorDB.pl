#!/home/chrisarg/perl5/perlbrew/perls/current/bin/perl
use v5.40;

use FindBin qw($Bin);
use lib $Bin;
use VectorIO qw(pack_vector_rows write_payload);
use Readonly;
use Getopt::Long;
use PDL;

sub usage {
    my ($msg) = @_;
    warn "$msg\n" if defined $msg;
    warn <<'USAGE';
Usage: $0 --dim <vector-dimension> --count <num-vectors> [--out <output-file>] [--seed <seed>]

Options:
  --dim,   -d   Number of features per vector (vector dimension)
  --count, -n   Number of vectors to generate (database length)
  --out,   -o   Output file path (default: vector_db.msgpack)
  --seed        Random seed (optional, for reproducible database)
  --help,  -h   Show this help message
USAGE
    exit($msg ? 1 : 0);
}

# Parse command line options
my $dim   = 128;
my $count = 1000;
my $out   = 'vector_db.msgpack';
my $seed = 100;
my $help;
GetOptions(
    'dim|d=i'   => \$dim,
    'count|n=i' => \$count,
    'out|o=s'   => \$out,
    'seed=i'    => \$seed,
    'help|h'    => \$help,
) or usage("Invalid options");

usage() if $help;

if ($dim <= 0) {
    usage("--dim must be a positive integer");
}
if ($count <= 0) {
    usage("--count must be a positive integer");
}

if (defined $seed) {
    PDL::srandom($seed);
}

# Generate simulated vector database
my $vectors = random($dim, $count)->float;
my $names = [ map { sprintf('vec%07d', $_ + 1) } 0 .. $count - 1 ];
# PDL stores data using a Perl scalar reference to the underlying data buffer, 
# so we need to dereference it to get the raw bytes; 
# Readony to ensure we don't accidentally modify the data
Readonly my $vector_data => ${ $vectors->get_dataref }; 

my $payload = {
    meta => {
        created_at   => scalar localtime,
        format       => 'messagepack',
        storage      => 'packed-float32-le',
        vector_dim   => $dim,
        vector_count => $count,
        seed         => $seed,
    },
    names       => $names,
    vector_data => $vector_data,
};

write_payload($out, $payload);

say "Wrote simulated vector database to $out";
say "  dimension: $dim";
say "  count:     $count";
say "  names:     vec0000001..vec" . sprintf("%07d", $count);
