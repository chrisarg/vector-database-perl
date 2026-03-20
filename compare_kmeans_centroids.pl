#!/home/chrisarg/perl5/perlbrew/perls/current/bin/perl
use v5.40;

use FindBin qw($Bin);
use lib $Bin;
use VectorIO qw(load_payload validate_vector_payload rebuild_vector_database);

use Getopt::Long;
use Time::HiRes qw(gettimeofday tv_interval);
use PDL;
use PDL::Stats::Kmeans;
use PDL::IO::CSV ':all';

sub strip_extension ($path) {
  my $base_path = $path;
  $base_path =~ s/\.[^.]+$//;
  return $base_path;
}

sub derive_data_csv_path ($database_path) {
  return strip_extension($database_path) . '.csv';
}

sub derive_centroid_csv_path ( $database_path, $suffix ) {
  return strip_extension($database_path) . $suffix . '.csv';
}

sub csv_escape ($value) {
  $value = '' if !defined $value;
  $value =~ s/"/""/g;
  return '"' . $value . '"';
}

sub data_row_lists ($data) {
  return $data->transpose->unpdl;
}

sub centroid_vector_lists ($result) {
  return centroid_rows($result)->unpdl;
}

sub format_vector ($row) {
  return '[' . join( ' ', map { sprintf( '%.6f', $_ ) } @$row ) . ']';
}

sub write_dataset_csv ( $path, $data, $vector_dim ) {
  my $rows = data_row_lists($data);
  open( my $fh, '>', $path ) or die "Unable to write '$path': $!";
  say {$fh} join( ',', map { 'dim' . $_ } 1 .. $vector_dim );
  for my $row (@$rows) {
    say {$fh} join( ',', map { sprintf( '%.10g', $_ ) } @$row );
  }
  close($fh) or die "Unable to close '$path': $!";
}

sub write_perl_centroids_csv ( $path, $full_result, $mini_result ) {
  my $full_rows = centroid_vector_lists($full_result);
  my $mini_rows = centroid_vector_lists($mini_result);
  my $row_count = @$full_rows > @$mini_rows ? scalar @$full_rows : scalar @$mini_rows;
  my $num_cols          =  ($full_result->{centroid}->dims)[1] ;
  my @header_cols = ("method",map { "C" . $_ } 1 .. $num_cols);
  open( my $fh, '>', $path ) or die "Unable to write '$path': $!";
  say {$fh}  join(',',@header_cols);
  for my $result (@$full_rows) {
    say {$fh} join( ',', "full", map { sprintf( '%.6f', $_ ) } @$result );
  }
  for my $result (@$mini_rows) {
    say {$fh} join( ',', "mini", map { sprintf( '%.6f', $_ ) } @$result );
  }
  close($fh) or die "Unable to close '$path': $!";
}

sub usage {
    my ($msg) = @_;
    warn "$msg\n" if defined $msg;
    warn <<'USAGE';
Usage: $0 --database <input-file> [--centroids <count>] [--batch-size <count>] [--iterations <count>]

Options:
  --database,   -d   Input MessagePack vector database produced by simulate_vectorDB.pl
  --centroids,  -c   Number of centroids to build (default: floor(sqrt(item_count)))
  --batch-size, -b   Mini-batch size (default: min(256, item_count))
  --iterations, -i   Maximum mini-batch update iterations (default: 200)
  --tolerance,  -t   Mini-batch normalized drift tolerance (default: 1e-3)
  --mb-trace        Print mini-batch iteration number and normalized convergence value
  --help,       -h   Show this help message
USAGE
    exit( $msg ? 1 : 0 );
}

sub sample_batch_indices ( $observation_count, $batch_size ) {
    return qsorti( random($observation_count) )
      ->slice( '0:' . ( $batch_size - 1 ) )
      ->sever;
}

sub sample_batch ( $data, $batch_size ) {
    my $indices = sample_batch_indices( $data->dim(0), $batch_size );
    return $data->dice_axis( 0, $indices )->sever;
}

sub compute_r2 ( $data, $ss_cv ) {
    my $ss_total =
        $data->badflag
      ? $data->var->average
      : $data->ss->sumover;

    return $data->badflag
      ? 1 - $ss_cv->average->average / $ss_total
      : 1 - $ss_cv->sumover->sumover / $ss_total;
}

sub run_full_kmeans ( $data, $centroid_count ) {
    return $data->kmeans(
        {
            NCLUS => $centroid_count,
            V     => 0,
        }
    );
}

sub initialize_kmeanspp_centroids ( $data, $centroid_count ) {
    my $rows              = $data->transpose->unpdl;
    my $observation_count = scalar @$rows;
    my $target_count =
        $centroid_count < $observation_count
      ? $centroid_count
      : $observation_count;
    my $vector_dim = scalar @{ $rows->[0] };
    my @selected   = ( int( rand($observation_count) ) );
    my %selected   = ( $selected[0] => 1 );
    my @min_dist_sq;

    while ( @selected < $target_count ) {
        my $last_center = $rows->[ $selected[-1] ];
        my $total       = 0.0;

        for my $row_index ( 0 .. $observation_count - 1 ) {
            if ( $selected{$row_index} ) {
                $min_dist_sq[$row_index] = 0.0;
                next;
            }

            my $dist_sq = 0.0;
            for my $dim_index ( 0 .. $vector_dim - 1 ) {
                my $delta =
                  $rows->[$row_index][$dim_index] - $last_center->[$dim_index];
                $dist_sq += $delta * $delta;
            }

            if ( !defined $min_dist_sq[$row_index]
                || $dist_sq < $min_dist_sq[$row_index] )
            {
                $min_dist_sq[$row_index] = $dist_sq;
            }
            $total += $min_dist_sq[$row_index];
        }

        my $next_index;
        if ( $total <= 0 ) {
            my @candidates =
              grep { !$selected{$_} } 0 .. $observation_count - 1;
            $next_index = $candidates[ int( rand(@candidates) ) ];
        }
        else {
            my $threshold  = rand($total);
            my $cumulative = 0.0;
            for my $row_index ( 0 .. $observation_count - 1 ) {
                next if $selected{$row_index};
                $cumulative += $min_dist_sq[$row_index];
                if ( $cumulative >= $threshold ) {
                    $next_index = $row_index;
                    last;
                }
            }

            if ( !defined $next_index ) {
                ($next_index) = grep { !$selected{$_} }
                  reverse 0 .. $observation_count - 1;
            }
        }

        push @selected, $next_index;
        $selected{$next_index} = 1;
    }

    return pdl( [ map { [ @{ $rows->[$_] } ] } @selected ] )->transpose->float;
}

sub repair_empty_centroids ( $data, $centroids ) {
    my $observation_count = $data->dim(0);
    my $cluster           = $data->assign($centroids);
    my $cluster_sizes     = $cluster->sumover;
    my @empty_clusters    = list which( $cluster_sizes == 0 );

    return ( $cluster, $cluster_sizes, 0 ) if !@empty_clusters;

    my $replacement_indices =
      qsorti( random($observation_count) )
      ->slice( '0:' . $#empty_clusters )
      ->sever;

    for my $empty_offset ( 0 .. $#empty_clusters ) {
        my $cluster_index     = $empty_clusters[$empty_offset];
        my $replacement_index = $replacement_indices->at($empty_offset);
        my $replacement = $data->slice("$replacement_index,:")->sever->squeeze;
        $centroids->slice("$cluster_index,:") .= $replacement->dummy(0);
    }

    $cluster       = $data->assign($centroids);
    $cluster_sizes = $cluster->sumover;
    return ( $cluster, $cluster_sizes, scalar @empty_clusters );
}

sub run_minibatch_kmeans ( $data, $centroid_count, $batch_size, $iterations,
    $trace = 0, $tolerance = 1e-3 )
{
  my $minibatch_start = [gettimeofday];
    my $observation_count    = $data->dim(0);
    my $effective_batch_size = int($batch_size);
    $effective_batch_size = 1 if $effective_batch_size < 1;
    $effective_batch_size = $observation_count
      if $effective_batch_size > $observation_count;

    my $max_iterations = int($iterations);
    $max_iterations = 1 if $max_iterations < 1;
    my $min_iterations     = 10;
    my $patience           = 5;
    my $relative_tolerance = defined($tolerance) ? 0.0 + $tolerance : 1e-3;
    my $epsilon            = 1e-12;
    my $dataset_scale =
      sqrt( ( ( $data * $data )->sum->sclr / $observation_count ) || 0.0 );
    $dataset_scale = 1.0 if $dataset_scale < $epsilon;

    my $seed_batch_size =
        $effective_batch_size < $centroid_count
      ? $centroid_count
      : $effective_batch_size;
    $seed_batch_size = $observation_count
      if $seed_batch_size > $observation_count;
    my $seed_batch = sample_batch( $data, $seed_batch_size );
    my $centroids =
      initialize_kmeanspp_centroids( $seed_batch, $centroid_count );
    my ($seed_cluster) = repair_empty_centroids( $seed_batch, $centroids );
    my ( $ss_cv, $seed_last );
    do {
        $seed_last = $seed_cluster;
        ( $centroids, $ss_cv ) = $seed_batch->centroid($seed_cluster);
        $seed_cluster = $seed_batch->assign($centroids);
    } while ( any long( abs( $seed_cluster - $seed_last ) ) );

    my $visit_counts      = zeroes( double, $centroid_count );
    my $stable_iterations = 0;

    for my $iteration ( 1 .. $max_iterations ) {
        my $batch              = sample_batch( $data, $effective_batch_size );
        my $previous_centroids = $centroids->copy;
        my $cluster_mask       = $batch->assign($centroids);
        my $assignments        = $cluster_mask->which_cluster;

        for my $cluster_index ( 0 .. $centroid_count - 1 ) {
            my $member_indices = which( $assignments == $cluster_index );
            next if !$member_indices->nelem;

            my $member_points = $batch->dice_axis( 0, $member_indices );
            my $member_count  = $member_indices->nelem;
            my $batch_mean =
              ( $member_points->sumover / $member_count )->sever->squeeze;

            my $previous_visits = $visit_counts->at($cluster_index);
            my $new_visits      = $previous_visits + $member_count;
            my $learning_rate   = $member_count / $new_visits;
            my $current_centroid =
              $centroids->slice("$cluster_index,:")->sever->squeeze;
            my $updated_centroid =
              $current_centroid * ( 1 - $learning_rate ) +
              $batch_mean * $learning_rate;

            $centroids->slice("$cluster_index,:") .=
              $updated_centroid->dummy(0);
            $visit_counts->set( $cluster_index, $new_visits );
        }

        my $centroid_delta = $centroids - $previous_centroids;
        my $normalized_drift =
          sqrt(
            ( $centroid_delta * $centroid_delta )->sum->sclr / $centroid_count )/ $dataset_scale;

        if ($trace) {
            printf( "minibatch iteration %d normalized_drift %.6e\n",
                $iteration, $normalized_drift );
        }

        if (   $iteration >= $min_iterations
            && $normalized_drift < $relative_tolerance )
        {
            $stable_iterations++;
            last if $stable_iterations >= $patience;
        }
        else {
            $stable_iterations = 0;
        }
    }

      my $batch_fit_seconds = tv_interval( $minibatch_start, [gettimeofday] );

    my $cluster;
    my $refined_centroids = $centroids;
      my $refinement_start = [gettimeofday];
    for my $repair_pass ( 1 .. $centroid_count ) {
        my $reinitialized;
        ( $cluster, undef, $reinitialized ) =
          repair_empty_centroids( $data, $refined_centroids );
        ( $refined_centroids, $ss_cv ) = $data->centroid($cluster);

        my $reassigned       = $data->assign($refined_centroids);
        my $reassigned_sizes = $reassigned->sumover;
        if ( !which( $reassigned_sizes == 0 )->nelem ) {
            $cluster = $reassigned;
            ( $refined_centroids, $ss_cv ) = $data->centroid($cluster);
            last;
        }
    }

        my $refinement_seconds = tv_interval( $refinement_start, [gettimeofday] );
        my $total_seconds = $batch_fit_seconds + $refinement_seconds;

    return (
          centroid           => $refined_centroids->sever->squeeze,
          cluster            => $cluster->sever->squeeze,
          n                  => $cluster->sever->squeeze->sumover,
          R2                 => compute_r2( $data, $ss_cv )->sever->squeeze,
          ss                 => $ss_cv->sever->squeeze,
          batch_fit_seconds  => $batch_fit_seconds,
          refine_seconds     => $refinement_seconds,
          total_fit_seconds  => $total_seconds,
    );
}

sub centroid_rows ($result) {
    my $cluster_count = $result->{n}->nelem;
    my @dims          = $result->{centroid}->dims;
    return $dims[0] == $cluster_count
      ? $result->{centroid}->transpose
      : $result->{centroid};
}

sub sorted_dimension_projections ($result) {
  my $dimension_lists = centroid_rows($result)->transpose->unpdl;
    return [
        map {
            [ sort { $a <=> $b } @$_ ]
        } @$dimension_lists
    ];
}

sub print_sorted_dimension_projections ( $full_result, $mini_result ) {
    my $full_dimensions = sorted_dimension_projections($full_result);
    my $mini_dimensions = sorted_dimension_projections($mini_result);

    say '';
    say 'Sorted centroid projections by dimension:';

    for my $dimension_index ( 0 .. $#$full_dimensions ) {
        my $full_values = join( ', ',
            map { sprintf( '%.6f', $_ ) }
              @{ $full_dimensions->[$dimension_index] } );
        my $mini_values = join( ', ',
            map { sprintf( '%.6f', $_ ) }
              @{ $mini_dimensions->[$dimension_index] } );

        say sprintf( '  dimension %d', $dimension_index + 1 );
        say '    full => [' . $full_values . ']';
        say '    mini => [' . $mini_values . ']';
    }
}

my $database_path = 'vector_db.msgpack';
my $centroid_count;
my $batch_size;
my $iterations = 200;
my $mb_trace   = 0;
my $tolerance  = 1e-3;
my $help;

GetOptions(
    'database|d=s'   => \$database_path,
    'centroids|c=i'  => \$centroid_count,
    'batch-size|b=i' => \$batch_size,
    'iterations|i=i' => \$iterations,
  'tolerance|t=f'  => \$tolerance,
    'mb-trace'       => \$mb_trace,
    'help|h'         => \$help,
) or usage('Invalid options');

usage()                                             if $help;
usage("Input file '$database_path' does not exist") if !-f $database_path;
usage('--centroids must be a positive integer')
  if defined($centroid_count) && $centroid_count <= 0;
usage('--batch-size must be a positive integer')
  if defined($batch_size) && $batch_size <= 0;
usage('--iterations must be a positive integer') if $iterations <= 0;
usage('--tolerance must be a non-negative number')
  if !defined($tolerance) || $tolerance < 0;

my $payload = load_payload($database_path);
validate_vector_payload($payload);
my $database = rebuild_vector_database( $payload, 1 );

my $source_count = $database->{meta}{vector_count};
my $vector_dim   = $database->{meta}{vector_dim};
my $data_csv_path = derive_data_csv_path($database_path);
my $perl_centroids_csv_path =
  derive_centroid_csv_path( $database_path, '_centroids_perl' );

if ( !defined $centroid_count ) {
    $centroid_count = int( sqrt($source_count) ) || 1;
}

usage('--centroids cannot exceed the number of database items')
  if $centroid_count > $source_count;

if ( !defined $batch_size ) {
    $batch_size = $source_count < 256 ? $source_count : 256;
}

write_dataset_csv( $data_csv_path, $database->{vectors}, $vector_dim );

say "Loaded database: $database_path";
say "  items:       $source_count";
say "  dimension:   $vector_dim";
say "  centroids:   $centroid_count";
say "  batch size:  $batch_size";
say "  iterations:  $iterations";
say "  tolerance:   $tolerance";

my $full_start   = [gettimeofday];
my %full_kmeans  = run_full_kmeans( $database->{vectors}, $centroid_count );
my $full_seconds = tv_interval( $full_start, [gettimeofday] );

my %mini_kmeans =
  run_minibatch_kmeans( $database->{vectors}, $centroid_count, $batch_size,
    $iterations, $mb_trace, $tolerance, );

write_perl_centroids_csv(
    $perl_centroids_csv_path,
    \%full_kmeans,
    \%mini_kmeans
);

say "";
say "Timing:";
say "  full kmeans:       " . sprintf( '%.6f', $full_seconds ) . ' seconds';
say "  mini-batch fit:    " . sprintf( '%.6f', $mini_kmeans{batch_fit_seconds} ) . ' seconds';
say "  mini-batch refine: " . sprintf( '%.6f', $mini_kmeans{refine_seconds} ) . ' seconds';
say "  mini-batch total:  " . sprintf( '%.6f', $mini_kmeans{total_fit_seconds} ) . ' seconds';
say "";
say "CSV exports:";
say "  data:              $data_csv_path";
say "  perl centroids:    $perl_centroids_csv_path";
say "";
say "r2 comparison:";
say "  full kmeans R2: " . sprintf( '%.6f', $full_kmeans{R2} );
say "  mini kmeans R2: " . sprintf( '%.6f', $mini_kmeans{R2} ); 
say "";

#print_sorted_dimension_projections( \%full_kmeans, \%mini_kmeans );
