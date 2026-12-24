#include <stdio.h>
#include <getopt.h>
#include <string.h>
#include <stdlib.h>
#include <stdarg.h>
#include <pthread.h>

#include <vector>
#include <deque>
#include <algorithm>
#include <map>
#include <unordered_map>
#include <string>
#include <climits>
#include <time.h>

#include "alignments.hpp"
#include "SeqSet.hpp"

char usage[] = "./bam-extractor [OPTIONS]:\n"
		"Required:\n"
		"\t-f STRING: fasta file containing the reference sequence\n"
		"\t-b STRING: path to BAM file\n"
		"Optional:\n"
		"\t-o STRING: prefix to the output file\n"
		"\t-t INT: number of threads (default: 1)\n"
		"\t-u: the flag or order of unaligned read-pair is not ordinary (default: not used)\n" 
		"\t--barcode STRING: the barcode field in the bam file (default: not used)\n"
		"\t--UMI STRING: the UMI field in the bam file (default: not used)\n"
		"\t--mateIdSuffixLen INT: the suffix length in read id for mate. (default: not used)\n"
		"\t--mateBuffer: on coordinate-sorted, indexed paired-end input with -u and -t 1, collect the candidates' mates while finding the candidates, instead of reading the file twice (default: not used)\n"
		"\tRepeat -f and -o (in the same order) to extract several targets in one pass; needs -t 1 and -u.\n";

static const char *short_options = "f:b:o:t:u" ;
static struct option long_options[] = {
			{ "barcode", required_argument, 0, 10000 },
			{ "UMI", required_argument, 0, 10001 },
			{ "mateIdSuffixLen", required_argument, 0, 10002},
			{ "mateBuffer", no_argument, 0, 10003},
			{ (char *)0, 0, 0, 0} 
			} ;

char buffer[100001] ;
char buffer2[100001] ;
char bufferQual[100001] ;
char bufferQual2[100001] ;
char seqBuffer[100001] ;
signed char nucToNum[26] = { 0, -1, 1, -1, -1, -1, 2, 
	-1, -1, -1, -1, -1, -1, 0,
	-1, -1, -1, -1, -1, 3,
	-1, -1, -1, -1, -1, -1 } ;

char numToNuc[4] = {'A', 'C', 'G', 'T'} ;


struct _interval
{
	int chrId ;
	int start, end ;

	bool operator<( const struct _interval &b ) const
	{
		if ( chrId != b.chrId )
			return chrId < b.chrId ;
		else if ( start != b.start )
			return start < b.start ;
		else 
			return end < b.end ;
	}
} ;

// Where a record is in file order.
struct _orderKey
{
	int rank ; // chrom id; INT_MAX for records without a position
	int64_t pos ;
	int64_t idx ; // among the records at this position (for records without a position: among all of them)

	bool operator<( const struct _orderKey &b ) const
	{
		if ( rank != b.rank )
			return rank < b.rank ;
		if ( pos != b.pos )
			return pos < b.pos ;
		return idx < b.idx ;
	}
} ;

// Gives the records of one read through the file, or through one index query, their keys. Both see the same records
// at one position, so a record gets the same key from either. Needs every record, also the secondary ones.
struct _orderKeyCounter
{
	int chrId ;
	int64_t pos ;
	int64_t idx ;

	_orderKeyCounter(): chrId( -2 ), pos( -2 ), idx( 0 ) {}

	struct _orderKey Next( int recordChrId, int64_t recordPos )
	{
		idx = ( recordChrId == chrId && recordPos == pos ) ? idx + 1 : 0 ;
		chrId = recordChrId ;
		pos = recordPos ;

		struct _orderKey key ;
		key.rank = ( chrId < 0 ) ? INT_MAX : chrId ;
		key.pos = ( chrId < 0 ) ? -1 : pos ;
		key.idx = idx ;
		return key ;
	}
} ;

struct _candidate
{
	char *mate1 ;
	char *mate2 ;

	char *qual1 ;
	char *qual2 ;

	// --mateBuffer only
	std::vector< std::pair<int, int64_t> > placements ; // primary records and mates named by the records that marked it
	struct _orderKey key1, key2 ;
	bool complete ;
} ;

struct _unmappedCandidate
{
	char *name ;

	char *mate1 ;
	char *mate2 ;

	char *qual1 ;
	char *qual2 ;
	
	char *barcode ;
	char *UMI ;
} ; 

// Pre-determined information
struct _threadInfo
{
	int tid ;
	
	FILE *fp1, *fp2 ;
	FILE *fpBc, *fpUMI ;
	SeqSet *refSet ;
	char *seqBuffer ;
	
	struct _unmappedCandidate *outputQueue ;
	int *oqCnt ;

	int *freeThreads ;
	int *ftCnt ;
	bool *initThreads ;
	

	pthread_mutex_t *lockOutput ;
	pthread_mutex_t *lockFreeThreads ;
	pthread_cond_t *condFreeThreads ;
} ;

struct _threadArg
{
	std::vector<struct _unmappedCandidate> candidates ;
	struct _threadInfo info ;
} ;


bool ValidAlternativeChrom( char *chrom )
{
	//if ( strstr( chrom, "_random" ) || strstr( chrom, "_alt" ) )
	if ( strstr( chrom, "_" ) || strstr( chrom, "." ) || strstr( chrom, "*" ) )
	{
		//if ( chrom[0] == 'c' && chrom[3] >= '0' && chrom[3] <= '9' )
		return true ;
	}
	//else if ( ( chrom[0] == 'G' && chrom[1] == 'I' ) || ( chrom[0] == 'G' && chrom[1] == 'L' ) )
	//	return true ;
	return false ;
}

void PrintLog( const char *fmt, ... )
{
	va_list args ;
	va_start( args, fmt ) ;
	vsprintf( buffer, fmt, args ) ;

	time_t mytime = time(NULL) ;
	struct tm *localT = localtime( &mytime ) ;
	char stime[500] ;
	strftime( stime, sizeof( stime ), "%c", localT ) ;
	fprintf( stderr, "[%s] %s\n", stime, buffer ) ;
}

bool IsLowComplexity( char *seq )
{
	int cnt[5] = {0, 0, 0, 0, 0} ;
	int i ;
	for ( i = 0 ; seq[i] ; ++i )
	{
		if ( seq[i] == 'N' )
			++cnt[4] ;
		else
			++cnt[ nucToNum[ seq[i] - 'A' ] ] ;
	}

	if ( cnt[0] >= i / 2 || cnt[1] >= i / 2 || cnt[2] >= i / 2 || cnt[3] >= i / 2 || cnt[4] >= i / 10 )
		return true ;

	int lowCnt = 0 ; 
	for ( i = 0 ; i < 4 ; ++i )
		if ( cnt[i] <= 2 )
			++lowCnt ;
	if ( lowCnt >= 2 )
		return true ;
	return false ;
}

void TrimName( std::string &name, int trimLen )
{
	int len = name.length() ;
	if (trimLen == -1)
	{
		if ( ( name[len - 1] == '1' || name[len - 1] == '2' ) 
				&& name[len - 2] == '/' )
		{
			name.erase( len - 2, 2 ) ; // Haven't tested yet.
		}
	}
	else
	{
		name.erase(len - trimLen, trimLen) ;
	}
}

void OutputSeq( FILE *fp, const char *name, char *seq, char *qual )
{
	if ( qual != NULL )
		fprintf( fp, "@%s\n%s\n+\n%s\n", name, seq, qual ) ;
	else
		fprintf( fp, ">%s\n%s\n", name, seq ) ;
}

// Maybe barcode read quality could be useful in future.
void OutputBarcode( FILE *fp, const char *name, char *barcode, char *qual )
{
	if ( barcode )
		fprintf( fp, ">%s\n%s\n", name, barcode ) ;
	else
		fprintf( fp, ">%s\nmissing_barcode\n", name ) ;
}

void *ProcessUnmappedReads_Thread( void *pArg )
{
	int i ;
	struct _threadArg &arg = *( (struct _threadArg *)pArg ) ;
	struct _threadInfo &info = arg.info ;
	int cnt = arg.candidates.size() ;
	SimpleVector<int> pick ;
	for ( i = 0 ; i < cnt ; ++i )
	{
		if ( arg.candidates[i].mate2 == NULL )
		{
			// single-end 
			if ( !IsLowComplexity( arg.candidates[i].mate1 ) 
				&& info.refSet->HasHitInSet( arg.candidates[i].mate1, info.seqBuffer ) )
			{
				pick.PushBack( i ) ;
			}
		}
		else
		{
			// paired-end
			if (  ( !IsLowComplexity( arg.candidates[i].mate1 ) && !IsLowComplexity( arg.candidates[i].mate2 ) ) 
				&& ( info.refSet->HasHitInSet( arg.candidates[i].mate1, info.seqBuffer ) 
					|| info.refSet->HasHitInSet( arg.candidates[i].mate2, info.seqBuffer ) ) )
			{
				pick.PushBack( i ) ;
			}
		}
	}
	
	// Output
	cnt = pick.Size() ;
	pthread_mutex_lock( info.lockOutput ) ;
	for ( i = 0 ; i < cnt ; ++i )
	{
		int k = pick[i] ;
		info.outputQueue[ *info.oqCnt ] = arg.candidates[k] ;
		++*(info.oqCnt) ;
		arg.candidates[k].name = NULL ;
	}

	if ( *info.oqCnt > 2 * arg.candidates.size() )
	{
		for ( i = 0 ; i < *info.oqCnt ; ++i )
		{
			OutputSeq( info.fp1, info.outputQueue[i].name, info.outputQueue[i].mate1, info.outputQueue[i].qual1 ) ;
			free( info.outputQueue[i].mate1 ) ;
			free( info.outputQueue[i].qual1 ) ;
			if ( info.outputQueue[i].mate2 != NULL )
			{
				OutputSeq( info.fp2, info.outputQueue[i].name, info.outputQueue[i].mate2, info.outputQueue[i].qual2 ) ;
				free( info.outputQueue[i].mate2 ) ;
				free( info.outputQueue[i].qual2 ) ;
			}
			if ( info.fpBc )
			{
				OutputBarcode( info.fpBc, info.outputQueue[i].name, info.outputQueue[i].barcode, NULL ) ;
				if ( info.outputQueue[i].barcode )
					free( info.outputQueue[i].barcode ) ;
			}

			if ( info.fpUMI )
			{
				OutputBarcode( info.fpUMI, info.outputQueue[i].name, info.outputQueue[i].UMI, NULL ) ;
				if ( info.outputQueue[i].UMI )
					free( info.outputQueue[i].UMI ) ;
			}
			free( info.outputQueue[i].name ) ;
		}
		*info.oqCnt = 0 ;
	}
	pthread_mutex_unlock( info.lockOutput ) ;
	
	// Release memory
	cnt = arg.candidates.size() ;
	for ( i = 0 ; i < cnt ; ++i )
	{
		if ( arg.candidates[i].name == NULL )
			continue ;

		free( arg.candidates[i].name ) ;
		free( arg.candidates[i].mate1 ) ;
		free( arg.candidates[i].qual1 ) ;
		if ( arg.candidates[i].mate2 != NULL )
		{
			free( arg.candidates[i].mate2 ) ;
			free( arg.candidates[i].qual2 ) ;
		}

		if ( arg.candidates[i].barcode != NULL )
			free( arg.candidates[i].barcode ) ;
		if ( arg.candidates[i].UMI != NULL )
			free( arg.candidates[i].UMI ) ;
	}

	pthread_mutex_lock( info.lockFreeThreads ) ;
	info.freeThreads[ *( info.ftCnt ) ] = info.tid ;
	++*(info.ftCnt) ;
	if ( *info.ftCnt == 1 )
		pthread_cond_signal( info.condFreeThreads ) ;
	pthread_mutex_unlock( info.lockFreeThreads ) ;
	pthread_exit( NULL ) ;
	return NULL ;
}

// Framework of work distribute model
void InitWork( pthread_t **threads, struct _threadArg **threadArgs, pthread_attr_t &attr, int threadCnt )
{
	int i ;
	struct _threadInfo info ;
	
	*threads = new pthread_t[ threadCnt ] ;
	*threadArgs = new struct _threadArg[ threadCnt ] ;
	pthread_attr_init( &attr ) ;
	pthread_attr_setdetachstate( &attr, PTHREAD_CREATE_JOINABLE ) ;

	int *freeThreads = new int[ threadCnt ] ;
	int *ftCnt = new int ;
	bool *initThreads = new bool[threadCnt] ;
	*ftCnt = threadCnt ;
	pthread_mutex_t *lockOutput = new pthread_mutex_t ;
	pthread_mutex_t *lockFreeThreads = new pthread_mutex_t ;
	pthread_cond_t *condFreeThreads = new pthread_cond_t ;
	
	pthread_mutex_init( lockOutput, NULL ) ;
	pthread_mutex_init( lockFreeThreads, NULL ) ;
	pthread_cond_init( condFreeThreads, NULL ) ;
	for ( i = 0 ; i < threadCnt ; ++i )
	{
		struct _threadInfo &info = (*threadArgs)[i].info ;
		info.tid = i ;
		info.freeThreads = freeThreads ;
		info.initThreads = initThreads ;
		info.ftCnt = ftCnt ;
		info.lockOutput = lockOutput ;
		info.lockFreeThreads = lockFreeThreads ;
		info.condFreeThreads = condFreeThreads ;

		freeThreads[i] = i ;
		initThreads[i] = false ;
	}
}

// Customize your own parameters here.
void InitCustomData( FILE *fp1, FILE *fp2, FILE *fpBc, FILE *fpUMI, SeqSet *refSet, struct _threadArg *threadArgs, int threadCnt )
{
	int i ; 
	struct _unmappedCandidate *outputQueue = new struct _unmappedCandidate[2048 * 5] ;
	int *oqCnt = new int ;
	*oqCnt = 0 ;
	for ( i = 0 ; i < threadCnt ; ++i )
	{
		threadArgs[i].info.fp1 = fp1 ;			
		threadArgs[i].info.fp2 = fp2 ;	
		threadArgs[i].info.fpBc = fpBc ;
		threadArgs[i].info.fpUMI = fpUMI ;
		threadArgs[i].info.refSet = refSet ;
		threadArgs[i].info.seqBuffer = new char[100001] ;
		threadArgs[i].info.outputQueue = outputQueue ;
		threadArgs[i].info.oqCnt = oqCnt ;
	}
}

void DistributeWork( std::vector<struct _unmappedCandidate> &work,
	struct _threadArg *threadArgs, pthread_t *threads, pthread_attr_t &attr, int threadCnt )
{
	int tid ;
	struct _threadInfo &info = threadArgs[0].info ;

	// Determine which thread to use
	//printf( "Threads status %d/%d.\n", *(info.ftCnt), threadCnt ) ;
	pthread_mutex_lock( info.lockFreeThreads ) ;
	if ( *(info.ftCnt) == 0 )
		pthread_cond_wait( info.condFreeThreads, info.lockFreeThreads ) ;
	tid = info.freeThreads[ *( info.ftCnt ) - 1 ] ;
	--*( info.ftCnt ) ;
	pthread_mutex_unlock( info.lockFreeThreads ) ;
	
	// Make sure the thread ends.
	if ( info.initThreads[tid] )
		pthread_join( threads[ tid ], NULL ) ;

	// Call the thread
	threadArgs[tid].candidates = work ;
	work.clear() ;
	info.initThreads[tid] = true ;
	//printf( "%d %lld %lld %lld\n", tid, threads, &attr, threadArgs + tid ) ;
	pthread_create( &threads[tid], &attr, ProcessUnmappedReads_Thread, (void *)( threadArgs + tid ) ) ;
}

void AddWorkQueue( struct _unmappedCandidate &c, std::vector<struct _unmappedCandidate> &work, 
	struct _threadArg *threadArgs, pthread_t *threads, pthread_attr_t &attr, int workLoad, int threadCnt )
{
	work.push_back( c ) ;
	if ( work.size() >= workLoad )
		DistributeWork( work, threadArgs, threads, attr, threadCnt ) ; 
}

void ReleaseCustomData( struct _threadArg *threadArgs, int threadCnt )
{
	int i ;
	for ( i = 0 ; i < threadCnt ; ++i )
		delete[] threadArgs[i].info.seqBuffer ;
	delete[] threadArgs[0].info.outputQueue ;
	delete threadArgs[0].info.oqCnt ;
}

void FinishWork( std::vector<struct _unmappedCandidate> work,  
	struct _threadArg *threadArgs, pthread_t *threads, pthread_attr_t &attr, int threadCnt )
{	
	int i ;
	DistributeWork( work, threadArgs, threads, attr, threadCnt ) ; 
	struct _threadInfo &info = threadArgs[0].info ;

	for ( i = 0 ; i < threadCnt ; ++i )
	{
		if ( info.initThreads[i] )
			pthread_join( threads[i], NULL ) ;
	}

	for ( i = 0 ; i < *info.oqCnt ; ++i )
	{
		OutputSeq( info.fp1, info.outputQueue[i].name, info.outputQueue[i].mate1, info.outputQueue[i].qual1 ) ;
		free( info.outputQueue[i].mate1 ) ;
		free( info.outputQueue[i].qual1 ) ;
		if ( info.outputQueue[i].mate2 != NULL )
		{
			OutputSeq( info.fp2, info.outputQueue[i].name, info.outputQueue[i].mate2, info.outputQueue[i].qual2 ) ;
			free( info.outputQueue[i].mate2 ) ;
			free( info.outputQueue[i].qual2 ) ;
		}
		if ( info.fpBc )
		{
			OutputBarcode( info.fpBc, info.outputQueue[i].name, info.outputQueue[i].barcode, NULL ) ;
			if ( info.outputQueue[i].barcode )
				free( info.outputQueue[i].barcode ) ;
		}
		if ( info.fpUMI )
		{
			OutputBarcode( info.fpUMI, info.outputQueue[i].name, info.outputQueue[i].UMI, NULL ) ;
			if ( info.outputQueue[i].UMI )
				free( info.outputQueue[i].UMI ) ;
		}
		free( info.outputQueue[i].name ) ;
	}
	// Release memory 
	delete[] threads ;
	pthread_attr_destroy( &attr ) ;
	delete[] info.freeThreads ;
	delete info.ftCnt ;
	delete[] info.initThreads ;
	pthread_mutex_destroy( info.lockOutput ) ;
	pthread_mutex_destroy( info.lockFreeThreads ) ;
	pthread_cond_destroy( info.condFreeThreads ) ;
	delete info.lockOutput ;
	delete info.lockFreeThreads ;
	delete info.condFreeThreads ;
	ReleaseCustomData( threadArgs, threadCnt ) ;
	delete[] threadArgs ;
}


struct _mateBufferPair
{
	struct _orderKey key ; // the later of the two primary records, where the two-pass run writes the pair
	std::string name, seq1, qual1, seq2, qual2 ;

	bool operator<( const struct _mateBufferPair &b ) const
	{
		return key < b.key ;
	}
} ;

// One T1K target (HLA, KIR, ...): its coord FASTA, gene intervals, candidates and outputs.
struct _target
{
	char prefix[1024] ;
	FILE *fpRef ;
	SeqSet *refSet ;
	std::vector<struct _interval> genes ;
	int geneCnt ;
	int tag ;
	std::map<std::string, struct _candidate> candidates ;
	std::map<std::string, int> usedName ; // For single-end case.
	FILE *fp1, *fp2, *fpBc, *fpUMI ;
	int outputCnt ;
	bool done ;
	std::vector<struct _mateBufferPair> pairs ; // --mateBuffer: complete pairs, written in file order at the end
} ;

bool mateBuffer = false ;
const int64_t mateWindow = 10000 ; // how far back on the chromosome the first pass keeps primary records

// --mateBuffer: names that became candidates while reading the current record.
std::vector< std::pair<struct _target *, std::string> > newCandidates ;

// --mateBuffer: remember where the primary records of this read and its mate are.
void AddPlacements( struct _candidate &c, Alignments &alignments )
{
	int chrId ;
	int64_t pos ;
	if ( alignments.IsPrimary() )
		c.placements.push_back( std::make_pair( alignments.GetChromId(), alignments.GetPos() ) ) ;
	alignments.GetMatePlacement( chrId, pos ) ;
	c.placements.push_back( std::make_pair( chrId, pos ) ) ;

	char *sa = alignments.GetFieldZ( (char *)"SA" ) ;
	while ( sa && *sa )
	{
		// SA:Z:rname,pos,strand,CIGAR,mapQ,NM;...
		char *comma = strchr( sa, ',' ) ;
		if ( !comma )
			break ;
		std::string chrom( sa, comma - sa ) ;
		c.placements.push_back( std::make_pair( alignments.GetChromIdFromName( chrom.c_str() ), atoll( comma + 1 ) - 1 ) ) ;
		sa = strchr( comma, ';' ) ;
		if ( sa )
			++sa ;
	}
}

void MarkCandidate( struct _target &t, std::string &name, Alignments &alignments )
{
	std::map<std::string, struct _candidate>::iterator it = t.candidates.find( name ) ;
	if ( it == t.candidates.end() )
	{
		it = t.candidates.insert( std::make_pair( name, _candidate() ) ).first ;
		it->second.mate1 = NULL ;
		it->second.mate2 = NULL ;
		it->second.complete = false ;
		if ( mateBuffer )
			newCandidates.push_back( std::make_pair( &t, name ) ) ;
	}
	if ( mateBuffer )
		AddPlacements( it->second, alignments ) ;
}

// The first pass over one record for one target. Returns 0, or EXIT_FAILURE on bad input.
int ScanRecord( struct _target &t, Alignments &alignments, bool abnormalUnalignedFlag, int threadCnt, int mateIdLen,
	char *bcField, char *umiField, std::vector<struct _unmappedCandidate> &threadsWorkQueue,
	struct _threadArg *threadArgs, pthread_t *threads, pthread_attr_t &attr )
{
	SeqSet &refSet = *t.refSet ;
	FILE *fp1 = t.fp1, *fp2 = t.fp2, *fpBc = t.fpBc, *fpUMI = t.fpUMI ;
	std::vector<struct _interval> &genes = t.genes ;

	if ( !alignments.IsTemplateAligned()
			|| ( alignments.IsAligned() && ValidAlternativeChrom( alignments.GetChromName( alignments.GetChromId() ) ) ) )
	{
		if ( !alignments.IsTemplateAligned() && alignments.fragStdev != 0
				&& !abnormalUnalignedFlag ) // And the two reads of unaligned template should come together.
		{
			alignments.GetReadSeq( buffer ) ;
			alignments.GetQual( bufferQual ) ;

			std::string name( alignments.GetReadId() ) ;
			strcpy( buffer2, buffer ) ;
			alignments.GetQual( bufferQual2 ) ;

			if ( !alignments.Next() )
			{
				fprintf( stderr, "Two reads from the unaligned fragment are not showing up together. Please use -u(--abnormalUnmapFlag from wrapper) option.\n") ;
				return EXIT_FAILURE ;
			}
			std::string mateName( alignments.GetReadId() ) ;
			alignments.GetReadSeq( buffer ) ;
			alignments.GetQual( bufferQual ) ;
			TrimName( name, mateIdLen ) ;
			TrimName( mateName, mateIdLen ) ;
			if ( name.compare( mateName ) != 0 )
			{
				fprintf( stderr, "%s\n%s\n", name.c_str(), mateName.c_str() ) ;
				fprintf( stderr, "Two reads from the unaligned fragment are not showing up together. Please use -u(--abnormalUnmapFlag from wrapper) option.\n") ;
				return EXIT_FAILURE ;
			}

			if ( threadCnt == 1 )
			{
				if ( ( !IsLowComplexity( buffer2 ) && !IsLowComplexity( buffer ) ) &&
						( refSet.HasHitInSet( buffer2, seqBuffer ) ||
						  refSet.HasHitInSet( buffer, seqBuffer ) ) )
				{
					if ( !alignments.IsFirstMate() )
					{
						OutputSeq( fp1, name.c_str(), buffer2, bufferQual2 ) ;
						OutputSeq( fp2, name.c_str(), buffer, bufferQual  ) ;
					}
					else
					{
						OutputSeq( fp1, name.c_str(), buffer, bufferQual ) ;
						OutputSeq( fp2, name.c_str(), buffer2, bufferQual2 ) ;
					}
					if ( fpBc != NULL )
						OutputBarcode( fpBc, name.c_str(), alignments.GetFieldZ( bcField ), NULL ) ;
					if ( fpUMI != NULL )
						OutputBarcode( fpUMI, name.c_str(), alignments.GetFieldZ( umiField ), NULL ) ;
				}
			}
			else
			{
				struct _unmappedCandidate nw ;
				nw.name = strdup( name.c_str() ) ;
				if ( !alignments.IsFirstMate() )
				{
					nw.mate1 = strdup( buffer2 ) ;
					nw.qual1 = strdup( bufferQual2 ) ;
					nw.mate2 = strdup( buffer ) ;
					nw.qual2 = strdup( bufferQual ) ;
				}
				else
				{
					nw.mate1 = strdup( buffer ) ;
					nw.qual1 = strdup( bufferQual ) ;
					nw.mate2 = strdup( buffer2 ) ;
					nw.qual2 = strdup( bufferQual2 ) ;
				}

				if ( bcField[0] && alignments.GetFieldZ( bcField ) )
					nw.barcode = strdup( alignments.GetFieldZ( bcField ) ) ;
				else
					nw.barcode = NULL ;

				if ( umiField[0] && alignments.GetFieldZ( umiField ) )
					nw.UMI = strdup( alignments.GetFieldZ( umiField ) ) ;
				else
					nw.UMI = NULL ;

				AddWorkQueue( nw, threadsWorkQueue, threadArgs, threads, attr, 2048, threadCnt - 1 ) ;
			}
			return 0 ;
		}

		if ( alignments.fragStdev != 0 )
		{
			// reads from alternative chromosomes, or the unmapped flag is not set appropriately
			alignments.GetReadSeq( buffer ) ;
			alignments.GetQual( bufferQual ) ;
			if ( !IsLowComplexity( buffer ) && refSet.HasHitInSet( buffer, seqBuffer ) )
			{
				std::string name( alignments.GetReadId() ) ;
				TrimName( name, mateIdLen ) ;
				MarkCandidate( t, name, alignments ) ;
			}
		}
		else
		{
			// single-end
			alignments.GetReadSeq( buffer ) ;
			alignments.GetQual( bufferQual ) ;
			if ( threadCnt == 1 ||  alignments.IsAligned() )
			{
				// If a read is from alternative chromosome, it could be multiple aligned,
				// so we need to check and mark the read id usage.
				std::string name ;
				if ( alignments.IsAligned() )
				{
					name = std::string( alignments.GetReadId() ) ;
					if ( t.usedName.find( name ) != t.usedName.end() )
						return 0 ;
				}
				if ( !IsLowComplexity( buffer ) && refSet.HasHitInSet( buffer, seqBuffer ) )
				{
					// No need to trim read id for single-end data.
					if ( alignments.IsAligned() )
						t.usedName[ name ] = 1 ;
					OutputSeq( fp1, alignments.GetReadId(), buffer, bufferQual ) ;
					if ( fpBc != NULL )
						OutputBarcode( fpBc, alignments.GetReadId(), alignments.GetFieldZ( bcField ), NULL ) ;
					if ( fpUMI != NULL )
						OutputBarcode( fpUMI, alignments.GetReadId(), alignments.GetFieldZ( umiField ), NULL ) ;
				}
			}
			else
			{
				struct _unmappedCandidate nw ;
				nw.name = strdup( alignments.GetReadId() ) ;
				nw.mate1 = strdup( buffer ) ;
				nw.qual1 = strdup( bufferQual ) ;
				nw.mate2 = NULL ;
				nw.qual2 = NULL ;
				if ( bcField[0] && alignments.GetFieldZ( bcField ) )
					nw.barcode = strdup( alignments.GetFieldZ( bcField ) ) ;
				else
					nw.barcode = NULL ;
				if ( umiField[0] && alignments.GetFieldZ( umiField ) )
					nw.UMI = strdup( alignments.GetFieldZ( umiField ) ) ;
				else
					nw.UMI = NULL ;
				AddWorkQueue( nw, threadsWorkQueue, threadArgs, threads, attr, 2048, threadCnt - 1 ) ;
			}
		}
		return 0 ;
	}

	if ( !alignments.IsAligned() ) // when reach here, it is parie-end case, and the other mate is aligned.
		return 0 ;

	// The aligned reads can reach here.
	int chrId = alignments.GetChromId() ;
	int start = (int)alignments.segments[0].a ;
	int end = (int)alignments.segments[ alignments.segCnt - 1 ].b ;
	while ( t.tag < t.geneCnt && ( chrId > genes[t.tag].chrId ||
				( chrId == genes[t.tag].chrId && start > genes[t.tag].end ) ) )
		++t.tag ;

	if ( t.tag >= t.geneCnt )
		return 0 ;
	if ( chrId < genes[t.tag].chrId
			|| ( chrId == genes[t.tag].chrId && end <= genes[t.tag].start ) )
		return 0 ;

	alignments.GetReadSeq( buffer ) ;
	if ( IsLowComplexity( buffer ) )
		return 0 ;

	// overlaps with reference gene location.
	if ( alignments.fragStdev != 0 )
	{
		std::string name( alignments.GetReadId() ) ;
		TrimName( name, mateIdLen ) ;
		MarkCandidate( t, name, alignments ) ;
	}
	else
	{
		std::string name( alignments.GetReadId() ) ;
		if ( t.usedName.find( name ) != t.usedName.end() )
			return 0 ;
		t.usedName[ name ] = 1 ;

		alignments.GetQual( bufferQual ) ;
		OutputSeq( fp1, alignments.GetReadId(), buffer, bufferQual ) ;
		if ( fpBc != NULL )
			OutputBarcode( fpBc, alignments.GetReadId(), alignments.GetFieldZ( bcField ), NULL ) ;
		if ( fpUMI != NULL )
			OutputBarcode( fpUMI, alignments.GetReadId(), alignments.GetFieldZ( umiField ), NULL ) ;
	}
	return 0 ;
}

// One primary mate of a paired-end candidate; writes the pair once both mates are in.
void AddMate( struct _target &t, const std::string &name, bool firstMate, char *seq, char *qual,
	char *barcode, char *umi )
{
	std::map<std::string, struct _candidate>::iterator it = t.candidates.find( name ) ;
	if ( it == t.candidates.end() )
		return ;

	if ( firstMate )
	{
		it->second.mate1 = strdup( seq ) ;
		it->second.qual1 = strdup( qual ) ;
	}
	else
	{
		it->second.mate2 = strdup( seq ) ;
		it->second.qual2 = strdup( qual ) ;
	}

	if ( it->second.mate1 != NULL && it->second.mate2 != NULL )
	{
		OutputSeq( t.fp1, name.c_str(), it->second.mate1, it->second.qual1 ) ;
		OutputSeq( t.fp2, name.c_str(), it->second.mate2, it->second.qual2 ) ;
		if ( t.fpBc != NULL )
			OutputBarcode( t.fpBc, name.c_str(), barcode, NULL ) ;
		if ( t.fpUMI != NULL )
			OutputBarcode( t.fpUMI, name.c_str(), umi, NULL ) ;
		free( it->second.mate1 ) ;
		free( it->second.mate2 ) ;
		free( it->second.qual1 ) ;
		free( it->second.qual2 ) ;

		it->second.mate1 = NULL ;
		it->second.mate2 = NULL ;

		++t.outputCnt ;
		if ( t.outputCnt == (int)t.candidates.size() )
			t.done = true ;
	}
}

// The second pass of the paired-end case over the records Next() returns.
void CollectMates( std::vector<struct _target> &targets, Alignments &alignments, bool abnormalUnalignedFlag, int mateIdLen,
	char *bcField, char *umiField )
{
	int targetCnt = targets.size() ;
	int doneCnt = 0 ;
	for ( int i = 0 ; i < targetCnt ; ++i )
		if ( targets[i].done )
			++doneCnt ;
	while ( doneCnt < targetCnt && alignments.Next() )
	{
		if ( !alignments.IsPrimary() )
			continue ;
		if ( !alignments.IsTemplateAligned() && !abnormalUnalignedFlag )
			// the sorted bam file should put all unaligned template at last (NO!).
			continue ;

		std::string name( alignments.GetReadId() ) ;
		TrimName( name, mateIdLen ) ;
		bool loaded = false ;
		for ( int i = 0 ; i < targetCnt ; ++i )
		{
			struct _target &t = targets[i] ;
			if ( t.done || t.candidates.find( name ) == t.candidates.end() )
				continue ;
			if ( !loaded )
			{
				alignments.GetReadSeq( buffer ) ;
				alignments.GetQual( bufferQual ) ;
				loaded = true ;
			}
			AddMate( t, name, alignments.IsFirstMate(), buffer, bufferQual,
				t.fpBc ? alignments.GetFieldZ( bcField ) : NULL, t.fpUMI ? alignments.GetFieldZ( umiField ) : NULL ) ;
			if ( t.done )
				++doneCnt ;
		}
	}
}

void ResetMates( struct _target &t )
{
	std::map<std::string, struct _candidate>::iterator it ;
	for ( it = t.candidates.begin() ; it != t.candidates.end() ; ++it )
	{
		if ( it->second.mate1 )
		{
			free( it->second.mate1 ) ;
			free( it->second.qual1 ) ;
		}
		if ( it->second.mate2 )
		{
			free( it->second.mate2 ) ;
			free( it->second.qual2 ) ;
		}
		it->second.mate1 = NULL ;
		it->second.mate2 = NULL ;
		it->second.complete = false ;
	}
	t.pairs.clear() ;
	t.outputCnt = 0 ;
	t.done = ( t.candidates.size() == 0 ) ;
}

// --mateBuffer: one primary mate of a candidate; keeps the pair once both mates are in.
void KeepMate( struct _target &t, const std::string &name, bool firstMate, char *seq, char *qual,
	const struct _orderKey &key )
{
	std::map<std::string, struct _candidate>::iterator it = t.candidates.find( name ) ;
	if ( it == t.candidates.end() || it->second.complete )
		return ;
	struct _candidate &c = it->second ;
	if ( firstMate ? c.mate1 != NULL : c.mate2 != NULL )
		return ;
	if ( firstMate )
	{
		c.mate1 = strdup( seq ) ;
		c.qual1 = strdup( qual ) ;
		c.key1 = key ;
	}
	else
	{
		c.mate2 = strdup( seq ) ;
		c.qual2 = strdup( qual ) ;
		c.key2 = key ;
	}
	if ( c.mate1 == NULL || c.mate2 == NULL )
		return ;

	struct _mateBufferPair p ;
	p.key = ( c.key1 < c.key2 ) ? c.key2 : c.key1 ;
	p.name = name ;
	p.seq1 = c.mate1 ;
	p.qual1 = c.qual1 ;
	p.seq2 = c.mate2 ;
	p.qual2 = c.qual2 ;
	t.pairs.push_back( p ) ;
	free( c.mate1 ) ;
	free( c.qual1 ) ;
	free( c.mate2 ) ;
	free( c.qual2 ) ;
	c.mate1 = c.mate2 = NULL ;
	c.complete = true ;
	++t.outputCnt ;
}

// --mateBuffer: gives the current primary record to every target; returns whether any of them has its read.
bool KeepMateInTargets( std::vector<struct _target> &targets, const std::string &name, Alignments &alignments,
	const struct _orderKey &key )
{
	bool isCandidate = false ;
	for ( size_t i = 0 ; i < targets.size() ; ++i )
	{
		if ( targets[i].candidates.find( name ) == targets[i].candidates.end() )
			continue ;
		if ( !isCandidate )
		{
			alignments.GetReadSeq( buffer ) ;
			alignments.GetQual( bufferQual ) ;
			isCandidate = true ;
		}
		KeepMate( targets[i], name, alignments.IsFirstMate(), buffer, bufferQual, key ) ;
	}
	return isCandidate ;
}

// A primary record the first pass already read, kept in case its read becomes a candidate later.
struct _heldRecord
{
	bam1_t *b ;
	std::string name ;
	struct _orderKey key ;
} ;

struct _mateBuffer
{
	std::deque<struct _heldRecord> ring ; // the last mateWindow bp of the current chromosome
	std::unordered_multimap<std::string, struct _heldRecord *> ringByName ; // deque keeps element addresses on push/pop
	std::unordered_map<std::string, std::vector<struct _heldRecord> > unplaced ; // no position; until both mates are seen
} ;

void KeepMateFromRecord( struct _target &t, const std::string &name, Alignments &alignments, struct _heldRecord &h )
{
	bam1_t *current = alignments.SwapRecord( h.b ) ;
	alignments.GetReadSeq( buffer2 ) ;
	alignments.GetQual( bufferQual2 ) ;
	KeepMate( t, name, alignments.IsFirstMate(), buffer2, bufferQual2, h.key ) ;
	alignments.SwapRecord( current ) ;
}

void DropOldestHeld( struct _mateBuffer &mb )
{
	struct _heldRecord &h = mb.ring.front() ;
	std::pair< std::unordered_multimap<std::string, struct _heldRecord *>::iterator,
		std::unordered_multimap<std::string, struct _heldRecord *>::iterator > range = mb.ringByName.equal_range( h.name ) ;
	for ( std::unordered_multimap<std::string, struct _heldRecord *>::iterator it = range.first ; it != range.second ; ++it )
		if ( it->second == &h )
		{
			mb.ringByName.erase( it ) ;
			break ;
		}
	bam_destroy1( h.b ) ;
	mb.ring.pop_front() ;
}

void ClearMateBuffer( struct _mateBuffer &mb )
{
	while ( !mb.ring.empty() )
		DropOldestHeld( mb ) ;
	std::unordered_map<std::string, std::vector<struct _heldRecord> >::iterator it ;
	for ( it = mb.unplaced.begin() ; it != mb.unplaced.end() ; ++it )
		for ( size_t k = 0 ; k < it->second.size() ; ++k )
			bam_destroy1( it->second[k].b ) ;
	mb.unplaced.clear() ;
}

// --mateBuffer, after the first pass looked at the current record: give the new candidates their mates read
// so far, give the current record to the candidates it belongs to, and keep it for later candidates.
void CatchMates( std::vector<struct _target> &targets, Alignments &alignments, struct _mateBuffer &mb,
	int mateIdLen, const struct _orderKey &key )
{
	for ( size_t i = 0 ; i < newCandidates.size() ; ++i )
	{
		struct _target &t = *newCandidates[i].first ;
		const std::string &name = newCandidates[i].second ;
		std::pair< std::unordered_multimap<std::string, struct _heldRecord *>::iterator,
			std::unordered_multimap<std::string, struct _heldRecord *>::iterator > range = mb.ringByName.equal_range( name ) ;
		for ( std::unordered_multimap<std::string, struct _heldRecord *>::iterator it = range.first ; it != range.second ; ++it )
			KeepMateFromRecord( t, name, alignments, *it->second ) ;
		std::unordered_map<std::string, std::vector<struct _heldRecord> >::iterator u = mb.unplaced.find( name ) ;
		if ( u != mb.unplaced.end() )
			for ( size_t k = 0 ; k < u->second.size() ; ++k )
				KeepMateFromRecord( t, name, alignments, u->second[k] ) ;
	}
	newCandidates.clear() ;

	if ( !alignments.IsPrimary() )
		return ;

	struct _heldRecord h ;
	h.name = alignments.GetReadId() ;
	TrimName( h.name, mateIdLen ) ;
	h.key = key ;
	bool isCandidate = KeepMateInTargets( targets, h.name, alignments, key ) ;

	if ( alignments.GetChromId() >= 0 )
	{
		while ( !mb.ring.empty() && ( mb.ring.front().key.rank != h.key.rank
				|| mb.ring.front().key.pos < h.key.pos - mateWindow ) )
			DropOldestHeld( mb ) ;
		h.b = alignments.TakeRecord() ;
		mb.ring.push_back( h ) ;
		mb.ringByName.insert( std::make_pair( h.name, &mb.ring.back() ) ) ;
	}
	else
	{
		std::vector<struct _heldRecord> &same = mb.unplaced[ h.name ] ;
		h.b = alignments.TakeRecord() ;
		same.push_back( h ) ;
		if ( same.size() >= 2 && !isCandidate )
		{
			for ( size_t k = 0 ; k < same.size() ; ++k )
				bam_destroy1( same[k].b ) ;
			mb.unplaced.erase( h.name ) ;
		}
	}
}

// --mateBuffer: read the mates the first pass could not keep from the index, around the placements named by the
// records that marked each incomplete candidate. Returns the number of regions read, or -1 without an index.
int FetchMates( std::vector<struct _target> &targets, Alignments &alignments, int mateIdLen )
{
	std::vector< std::pair<int, int64_t> > positions ;
	for ( size_t i = 0 ; i < targets.size() ; ++i )
	{
		std::map<std::string, struct _candidate>::iterator it ;
		for ( it = targets[i].candidates.begin() ; it != targets[i].candidates.end() ; ++it )
			if ( !it->second.complete )
				for ( size_t k = 0 ; k < it->second.placements.size() ; ++k )
					if ( it->second.placements[k].first >= 0 && it->second.placements[k].second >= 0 )
						positions.push_back( it->second.placements[k] ) ;
	}
	std::sort( positions.begin(), positions.end() ) ;

	int regionCnt = 0 ;
	size_t i = 0 ;
	while ( i < positions.size() )
	{
		int chrId = positions[i].first ;
		int64_t beg = positions[i].second ;
		int64_t end = beg + 1 ;
		for ( ++i ; i < positions.size() && positions[i].first == chrId && positions[i].second < end + 1000 ; ++i )
			end = positions[i].second + 1 ;

		if ( !alignments.QueryRegion( chrId, beg, end ) )
			return -1 ;
		++regionCnt ;
		struct _orderKeyCounter keyCounter ;
		while ( alignments.Next() )
		{
			if ( alignments.GetPos() < beg ) // overlaps the region but starts before it; its position has its own region
				continue ;
			struct _orderKey key = keyCounter.Next( alignments.GetChromId(), alignments.GetPos() ) ;
			if ( !alignments.IsPrimary() )
				continue ;
			std::string name( alignments.GetReadId() ) ;
			TrimName( name, mateIdLen ) ;
			KeepMateInTargets( targets, name, alignments, key ) ;
		}
	}
	return regionCnt ;
}

int main( int argc, char *argv[] )
{
	if ( argc <= 1 )
	{
		fprintf( stderr, "%s", usage ) ;
		return 0 ;
	}

	int c, option_index ;
	option_index = 0 ;
	char bcField[1024] = "" ; // barcode field in bam file.
	char umiField[1024] = "" ; // UMI field
	Alignments alignments ;
	bool abnormalUnalignedFlag = false ;
	int kmerLength = 9  ;
	int threadCnt = 1 ;
	int mateIdLen = -1 ;
	std::vector<std::string> refFiles ;
	std::vector<std::string> prefixes ;

	while ( 1 )
	{
		c = getopt_long( argc, argv, short_options, long_options, &option_index ) ;

		if ( c == -1 )
			break ;

		if ( c == 'f' )
		{
			refFiles.push_back( optarg ) ;
		}
		else if ( c == 'b' )
		{
			alignments.Open( optarg ) ;
		}
		else if ( c == 'o' )
		{
			prefixes.push_back( optarg ) ;
		}
		else if ( c == 'u' )
		{
			abnormalUnalignedFlag = true ;
		}
		else if ( c == 't' )
		{
			threadCnt = atoi( optarg ) ;
		}
		else if ( c == 10000 ) // barcode
		{
			strcpy( bcField, optarg ) ;
		}
		else if ( c == 10001 ) // UMI
		{
			strcpy( umiField, optarg ) ;
		}
		else if ( c == 10002 ) // mateIdSuffixLen
		{
			mateIdLen = atoi( optarg ) ;
		}
		else if ( c == 10003 ) // mateBuffer
		{
			mateBuffer = true ;
		}
		else
		{
			fprintf( stderr, "Unknown parameter %s\n", optarg ) ;
			return EXIT_FAILURE ;
		}
	}

	if ( refFiles.size() == 0 )
	{
		fprintf( stderr, "Need to use -f to specify the reference sequence.\n" ) ;
		return EXIT_FAILURE ;
	}

	if ( !alignments.IsOpened() )
	{
		fprintf( stderr, "Need to use -b to specify the BAM file.\n" ) ;
		return EXIT_FAILURE ;
	}

	int targetCnt = refFiles.size() ;
	if ( targetCnt > 1 && prefixes.size() != refFiles.size() )
	{
		fprintf( stderr, "Need one -o for each -f.\n" ) ;
		return EXIT_FAILURE ;
	}
	if ( targetCnt > 1 && ( threadCnt > 1 || !abnormalUnalignedFlag ) )
	{
		fprintf( stderr, "Several -f need -t 1 and -u.\n" ) ;
		return EXIT_FAILURE ;
	}

	std::vector<struct _target> targets( targetCnt ) ;
	for ( int i = 0 ; i < targetCnt ; ++i )
	{
		struct _target &t = targets[i] ;
		t.fpRef = fopen( refFiles[i].c_str(), "r" ) ;
		if ( t.fpRef == NULL )
		{
			fprintf( stderr, "Can not open %s.\n", refFiles[i].c_str() ) ;
			return EXIT_FAILURE ;
		}
		t.refSet = new SeqSet( kmerLength ) ;
		t.refSet->InputRefFa( (char *)refFiles[i].c_str() ) ;
		if ( prefixes.size() == 0 )
			strcpy( t.prefix, "toassemble" ) ;
		else if ( targetCnt == 1 )
			strcpy( t.prefix, prefixes.back().c_str() ) ;
		else
			strcpy( t.prefix, prefixes[i].c_str() ) ;
		t.tag = 0 ;
		t.fp1 = t.fp2 = t.fpBc = t.fpUMI = NULL ;
		t.outputCnt = 0 ;
		t.done = false ;
	}

	// Scan the header to store the coordinates of the intervals
	char geneName[101] ;
	char chrom[101] ;
	int start, end ;
	char strand[3] ;

	PrintLog( "Start to extract candidate reads from bam file." ) ;

	for ( int i = 0 ; i < targetCnt ; ++i )
	{
		struct _target &t = targets[i] ;
		while ( fscanf( t.fpRef, "%s %s %d %d %s", geneName, chrom, &start, &end, strand ) != EOF )
		{
			struct _interval ni ;
			ni.chrId = alignments.GetChromIdFromName( chrom ) ;
			ni.start = start ;
			ni.end = end ;

			t.genes.push_back( ni ) ;

			fscanf( t.fpRef, "%s", buffer ) ;
		}

		t.geneCnt = t.genes.size() ;
		std::sort( t.genes.begin(), t.genes.end() ) ;
	}

	// Go through the BAM file to output the read id.
	alignments.GetGeneralInfo( true ) ;
	alignments.Rewind() ;

	for ( int i = 0 ; i < targetCnt ; ++i )
	{
		SeqSet &refSet = *targets[i].refSet ;
		int targetKmerLength = kmerLength ;
		int hitLenRequired = 21 ;
		if ( alignments.fragStdev == 0 )
			hitLenRequired = 17 ; // For single end, be more aggressive.
		if ( alignments.readLen / 5 > hitLenRequired )
			hitLenRequired = alignments.readLen / 5 ;
		refSet.SetHitLenRequired( hitLenRequired ) ;

		int newKmerLength = refSet.InferKmerLength() ;
		if (newKmerLength > targetKmerLength)
		{
			targetKmerLength = newKmerLength ;
			if (targetKmerLength > hitLenRequired)
				hitLenRequired = targetKmerLength ;
			refSet.UpdateKmerLength(targetKmerLength) ;
		}
	}

	for ( int i = 0 ; i < targetCnt ; ++i )
	{
		struct _target &t = targets[i] ;
		if ( alignments.fragStdev == 0 )
		{
			sprintf( buffer, "%s.fq", t.prefix ) ;
			t.fp1 = fopen( buffer, "w" ) ;
		}
		else
		{
			sprintf( buffer, "%s_1.fq", t.prefix ) ;
			t.fp1 = fopen( buffer, "w" ) ;
			sprintf( buffer, "%s_2.fq", t.prefix ) ;
			t.fp2 = fopen( buffer, "w" ) ;
		}
		if ( bcField[0] )
		{
			sprintf( buffer, "%s_bc.fa", t.prefix ) ;
			t.fpBc = fopen( buffer, "w" ) ;
		}
		if ( umiField[0] )
		{
			sprintf( buffer, "%s_umi.fa", t.prefix ) ;
			t.fpUMI = fopen( buffer, "w" ) ;
		}
	}

	pthread_t *threads = NULL ;
	struct _threadArg *threadArgs = NULL ;
	pthread_attr_t attr ;
	std::vector<struct _unmappedCandidate> threadsWorkQueue ;
	if ( threadCnt > 1 )
	{
		InitWork( &threads, &threadArgs, attr, threadCnt - 1 ) ;
		InitCustomData( targets[0].fp1, targets[0].fp2, targets[0].fpBc, targets[0].fpUMI, targets[0].refSet, threadArgs, threadCnt - 1 ) ;
	}

	if ( mateBuffer && ( alignments.fragStdev == 0 || !abnormalUnalignedFlag || threadCnt > 1 || bcField[0] || umiField[0] ) )
	{
		PrintLog( "--mateBuffer needs paired-end input, -u and -t 1, without --barcode or --UMI; reading the file twice." ) ;
		mateBuffer = false ;
	}
	struct _mateBuffer mb ;
	struct _orderKeyCounter keyCounter ;
	// assuming the input is sorted by coordinate.
	while ( alignments.Next() )
	{
		for ( int i = 0 ; i < targetCnt ; ++i )
		{
			if ( ScanRecord( targets[i], alignments, abnormalUnalignedFlag, threadCnt, mateIdLen, bcField, umiField,
				threadsWorkQueue, threadArgs, threads, attr ) != 0 )
				return EXIT_FAILURE ;
		}
		if ( mateBuffer )
			CatchMates( targets, alignments, mb, mateIdLen, keyCounter.Next( alignments.GetChromId(), alignments.GetPos() ) ) ;
	}

	if ( threadCnt > 1 )
	{
		FinishWork( threadsWorkQueue, threadArgs, threads, attr, threadCnt - 1 ) ;
	}

	if ( alignments.fragStdev == 0 ) // Single-end can terminate here.
	{
		for ( int i = 0 ; i < targetCnt ; ++i )
		{
			fclose( targets[i].fp1 ) ;
			fclose( targets[i].fpRef ) ;
			if ( targets[i].fpBc != NULL )
				fclose( targets[i].fpBc ) ;
			if ( targets[i].fpUMI != NULL )
				fclose( targets[i].fpUMI ) ;
		}
		alignments.Close() ;
		PrintLog( "Finish extracting reads." ) ;
		return 0 ;
	}
	// Case of pair-end data set.
	// Go through the BAM file again to output the candidates
	PrintLog( "Finish obtaining the candidate read ids." ) ;

	for ( int i = 0 ; i < targetCnt ; ++i )
		PrintLog( "Target %s: %d candidates.", targets[i].prefix, (int)targets[i].candidates.size() ) ;

	bool collected = false ;
	if ( mateBuffer )
	{
		ClearMateBuffer( mb ) ;
		int firstPassCnt = 0 ;
		for ( int i = 0 ; i < targetCnt ; ++i )
			firstPassCnt += targets[i].outputCnt ;
		time_t fetchStart = time( NULL ) ;
		int regionCnt = FetchMates( targets, alignments, mateIdLen ) ;
		int completeCnt = 0 ;
		for ( int i = 0 ; i < targetCnt ; ++i )
			completeCnt += targets[i].outputCnt ;
		if ( regionCnt < 0 )
			PrintLog( "Mate buffer: no coordinate-sorted index for the input." ) ;
		else
			PrintLog( "Mate buffer: %d pairs complete in the first pass; %d more from %d indexed regions in %d s.",
				firstPassCnt, completeCnt - firstPassCnt, regionCnt, (int)( time( NULL ) - fetchStart ) ) ;

		int incomplete = 0 ;
		for ( int i = 0 ; i < targetCnt ; ++i )
		{
			std::map<std::string, struct _candidate>::iterator it ;
			for ( it = targets[i].candidates.begin() ; it != targets[i].candidates.end() ; ++it )
			{
				if ( it->second.complete )
					continue ;
				if ( incomplete < 10 )
					PrintLog( "Mate buffer: %s of %s misses %s.", it->first.c_str(), targets[i].prefix,
						it->second.mate1 ? "mate 2" : ( it->second.mate2 ? "mate 1" : "both mates" ) ) ;
				++incomplete ;
			}
		}
		if ( regionCnt >= 0 && incomplete == 0 )
		{
			for ( int i = 0 ; i < targetCnt ; ++i )
			{
				struct _target &t = targets[i] ;
				std::stable_sort( t.pairs.begin(), t.pairs.end() ) ;
				for ( size_t k = 0 ; k < t.pairs.size() ; ++k )
				{
					OutputSeq( t.fp1, t.pairs[k].name.c_str(), &t.pairs[k].seq1[0], &t.pairs[k].qual1[0] ) ;
					OutputSeq( t.fp2, t.pairs[k].name.c_str(), &t.pairs[k].seq2[0], &t.pairs[k].qual2[0] ) ;
				}
			}
			collected = true ;
		}
		else
			PrintLog( "Mate buffer: %d candidates miss a mate; reading the file again.", incomplete ) ;
	}

	if ( !collected )
	{
		alignments.Rewind() ;
		for ( int i = 0 ; i < targetCnt ; ++i )
			ResetMates( targets[i] ) ;
		CollectMates( targets, alignments, abnormalUnalignedFlag, mateIdLen, bcField, umiField ) ;
	}

	for ( int i = 0 ; i < targetCnt ; ++i )
	{
		struct _target &t = targets[i] ;
		fclose( t.fp1 ) ;
		if ( t.fp2 != NULL )
			fclose( t.fp2 ) ;
		if ( t.fpBc != NULL )
			fclose( t.fpBc ) ;
		if ( t.fpUMI != NULL )
			fclose( t.fpUMI ) ;
		fclose( t.fpRef ) ;
	}
	PrintLog( "Finish extracting reads." ) ;
	return 0 ;
}
