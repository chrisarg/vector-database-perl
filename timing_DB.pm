#!/home/chrisarg/perl5/perlbrew/perls/current/bin/perl
use v5.40;

use FindBin qw($Bin);
use lib $Bin;
use VectorIO qw(load_payload validate_vector_payload rebuild_vector_database);


use Benchmark::CSV;
use Getopt::Long;
use PDL;

sub usage {
    my ($msg) = @_;
    warn "$msg\n" if defined $msg;
        warn <<'USAGE';
Usage: $0 --in <input-file> --iterations <count>

Options:
    --in,         -i   Input MessagePack file produced by simulate_vectorDB.pl
    --iterations, -n   Number of benchmark iterations to run
    --help,       -h   Show this help message
USAGE
    exit($msg ? 1 : 0);
}

sub read_database ($path) {
    my $payload = load_payload($path);
    validate_vector_payload($payload);
    return rebuild_vector_database($payload);
}

sub benchmark_read_database ($path, $iterations) {
    my $csv_output = '';
    open my $output_fh, '>', \$csv_output
        or die "Failed to open in-memory benchmark output: $!";

    my $benchmark = Benchmark::CSV->new(
        output_fh     => $output_fh,
        sample_size   => 1,
        timing_method => 'hires_wall',
    );

    $benchmark->add_instance(
        'read_database' => sub {
            my $database = read_database($path);
            return scalar @{ $database->{names} };
        }
    );

    $benchmark->run_iterations($iterations);
    close $output_fh or die "Failed to close in-memory benchmark output: $!";

    my @lines = grep { length } split /\n/, $csv_output;
    die "Benchmark output did not contain any timing samples\n" if @lines < 2;

    my @timings = map { 0.0 + $_ } @lines[1 .. $#lines];
    my $samples = pdl(\@timings)->double;
    my $average = $samples->avg;
    my $stddev = sqrt((($samples - $average) ** 2)->avg);

    return ($csv_output, $samples, $average, $stddev);
}

my $input_file;
my $iterations;
my $help;

GetOptions(
    'in|i=s'         => \$input_file,
    'iterations|n=i' => \$iterations,
    'help|h'         => \$help,
) or usage('Invalid options');

usage() if $help;
usage('Missing required option --in') if !defined($input_file);
usage('Missing required option --iterations') if !defined($iterations);
usage("Input file '$input_file' does not exist") if !-f $input_file;
usage('Iterations must be a positive integer') if $iterations <= 0;

my ($csv_output, $samples, $average, $stddev) = benchmark_read_database($input_file, $iterations);

print $csv_output;
printf "average,%0.6f\n", $average;
printf "stddev,%0.6f\n", $stddev;
