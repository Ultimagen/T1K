// The class handles reading the bam file

#ifndef _LSONG_ALIGNMENT_HEADER
#define _LSONG_ALIGNMENT_HEADER

#ifdef HTSLIB
  #include "htslib-1.15.1/htslib/sam.h"
#else
	#include "samtools-0.1.19/sam.h"
#endif

#include <map>
#include <string>
#include <vector>
#include <utility>
#include <algorithm>
#include <assert.h>
#include <iostream>
#include <stdlib.h>
#include <math.h>

#include "defs.h"


#ifdef HTSLIB
	#define bam1_cigar(b) ((uint32_t*)((b)->data + (b)->core.l_qname))
	#define bam1_qname(b) ((char*)((b)->data))
	#define bam1_qual(b) ((b)->data + (b)->core.n_cigar*4 + (b)->core.l_qname + (((b)->core.l_qseq + 1)>>1))
	#define bam1_seq(b) ((b)->data + (b)->core.n_cigar*4 + (b)->core.l_qname)
	#define bam1_seqi(s, i) ((s)[(i)>>1] >> ((~(i)&1)<<2) & 0xf)
#endif

class Alignments
{
private:
#ifdef HTSLIB
  samFile *fpSam ;
#else
	samfile_t *fpSam ;
#endif

#ifdef HTSLIB
	bam_hdr_t *bHdr ;
#else
	bam_header_t *bHdr ;
#endif
	bam1_t *b ;
#ifdef HTSLIB
	hts_idx_t *idx ;
	hts_itr_t *itr ;
#endif

	char fileName[1024] ;
	bool opened ;	
	std::map<std::string, int> chrNameToId ;
	bool allowSupplementary ;
	bool allowClip ;
	bool hasClipHead, hasClipTail ;
	int segmentsSum ; // the sum of segments.

	bool atBegin ;
	bool atEnd ;

	static int CompInt( const void *p1, const void *p2 )
	{
		return (*(int *)p1 ) - (*(int *)p2 ) ;
	}

	void Open()
	{
#ifdef HTSLIB
		fpSam = sam_open( fileName, "r" ) ;
		bHdr = sam_hdr_read(fpSam) ;
#else
		fpSam = samopen( fileName, "rb", 0 ) ;
		bHdr = fpSam->header ;
#endif
		if ( !bHdr )
		{
			fprintf( stderr, "Can not open %s.\n", fileName ) ;
			exit( 1 ) ;
		}

		// Collect the chromosome information
		for ( int i = 0 ; i < bHdr->n_targets ; ++i )		
		{
			std::string s( bHdr->target_name[i] ) ;
			chrNameToId[s] = i ;
		}
		opened = true ;
		atBegin = true ;
		atEnd = false ;
	}
public:
	struct _pair64 segments[MAX_SEG_COUNT] ;		
	int segCnt ;

	int totalReadCnt ;
	int fragLen, fragStdev ;
	int readLen ;
	bool matePaired ;
	
	Alignments() 
	{ 
		b = NULL ; 
#ifdef HTSLIB
		idx = NULL ;
		itr = NULL ;
#endif
		opened = false ; 
		atBegin = true ;
		atEnd = false ;
		allowSupplementary = false ;
		allowClip = true ;

		totalReadCnt = 0 ;
		fragLen = 0 ;
		fragStdev = 0 ;
		readLen = 0 ;
		matePaired = false ;
	}
	~Alignments() 
	{
		if ( fpSam )
#ifdef HTSLIB
			sam_close( fpSam ) ;
#else
			samclose( fpSam ) ;
#endif
		
		if ( b )
			bam_destroy1( b ) ;
	}

	void Open( char *file )
	{
		strcpy( fileName, file ) ;
		Open() ;
	}

	void Rewind()
	{
		Close() ;
		Open() ;

		atBegin = true ;
		atEnd = false ;
	}

	void Close()
	{
#ifdef HTSLIB
			ClearRegions() ;
			sam_close( fpSam ) ;
#else
			samclose( fpSam ) ;
#endif
		fpSam = NULL ;
	}

	bool IsOpened()
	{
		return opened ;
	}

	bool IsAtBegin()
	{
		return atBegin ;
	}

	bool IsAtEnd()
	{
		return atEnd ;
	}

	bool HasClip()
	{
		return hasClipHead || hasClipTail ;
	}

	bool HasClipHead()
	{
		return hasClipHead ;
	}
	bool HasClipTail()
	{
		return hasClipTail ;
	}

	int Next()
	{
		int i ;
		int start = 0, len = 0 ;
		uint32_t *rawCigar ;

		if ( atBegin == true )
			totalReadCnt = 0 ;

		atBegin = false ;
		while ( 1 )
		{
			while ( 1 )
			{
				if ( b )
					bam_destroy1( b ) ;
				b = bam_init1() ;

#ifdef HTSLIB
				if ( ( itr ? sam_itr_next( fpSam, itr, b ) : sam_read1( fpSam, bHdr, b ) ) <= 0 )
#else
				if ( samread( fpSam, b ) <= 0 )
#endif
				{
					atEnd = true ;
					return 0 ;
				}

				if ( ( b->core.flag & 0x900 ) == 0 )
					++totalReadCnt ;
				
				//if ( b->core.flag & 0xC )
				//	continue ;

				//if ( ( b->core.flag & 0x900 ) == 0 )
					break ;
			}
			
			// to many repeat.
			/*if ( bam_aux_get( b, "NH" ) )
			{
				if ( bam_aux2i( bam_aux_get( b, "NH" ) ) >= 5 )
					continue ;
			}*/

			// Compute the exons segments from the reads
			segCnt = 0 ;
			start = b->core.pos ; //+ 1 ;
			rawCigar = bam1_cigar( b ) ; 
			// Check whether the query length is compatible with the read
			
			//if ( bam_cigar2qlen( &b->core, rawCigar ) != b->core.l_qseq ) 
			//	continue ;

			bool clipMiddle = false ;
			int clipSum = 0 ;
			hasClipHead = hasClipTail = false ;
			len = 0 ;
			segmentsSum = 0 ;
			for ( i = 0 ; i < b->core.n_cigar ; ++i )
			{
				int op = rawCigar[i] & BAM_CIGAR_MASK ;
				int num = rawCigar[i] >> BAM_CIGAR_SHIFT ;

				switch ( op )
				{
					case BAM_CMATCH:
					case BAM_CDEL:
						len += num ; break ;
					case BAM_CSOFT_CLIP:
					case BAM_CHARD_CLIP:
					case BAM_CPAD:
					{
						if ( i == 0 )
							hasClipHead = true ;
						else if ( i == b->core.n_cigar - 1 )
							hasClipTail = true ;
						else 
							clipMiddle = true ;
					
						clipSum += num ;
					}
					case BAM_CINS:
						num = 0 ; break ;
					case BAM_CREF_SKIP:
						{
							segments[ segCnt ].a = start ;
							segments[ segCnt ].b = start + len - 1 ;
							++segCnt ;
							segmentsSum += len ;
							start = start + len + num ;
							len = 0 ;
						} break ;
					default:
						len += num ; break ;
				}
			}
			/*if ( clipMiddle ) // should never happend
				continue ;

			if ( clipSum >= 2 && !allowClip )
				continue ;*/

			if ( len > 0 )
			{
				segments[ segCnt ].a = start ;
				segments[ segCnt ].b = start + len - 1 ;
				++segCnt ;
				segmentsSum += len ;
			}
			/*if ( !strcmp( bam1_qname( b ), "chr1:109656301-109749401W:ENST00000490758.2:381:1480:1090:1290:X" ) )
			{
				for ( i = 0 ; i < segCnt ; ++i )
					printf( "(%d %d) ", segments[i].a, segments[i].b ) ;
				printf( "\n" ) ;
			}*/
			
			// Check whether the mates are compatible
			//int mChrId = b->core.mtid ;
			/*int64_t mPos = b->core.mpos ;

			if ( b->core.mtid == b->core.tid )
			{
				for ( i = 0 ; i < segCnt - 1 ; ++i )
				{
					if ( mPos >= segments[i].b && mPos <= segments[i + 1].a )
						break ;
				}
				if ( i < segCnt - 1 )
					continue ;
			}*/
			
			break ;
		}

		return 1 ;
	}


	int GetChromId()
	{
		return b->core.tid ; 
	}

	int64_t GetPos()
	{
		return b->core.pos ;
	}

	// Unlike GetMatePosition, also reports an unmapped mate placed next to this read.
	void GetMatePlacement( int &chrId, int64_t &pos )
	{
		chrId = b->core.mtid ;
		pos = b->core.mpos ;
	}

	// Gives the current record to the caller, who frees it with bam_destroy1; Next() starts a new one.
	bam1_t *TakeRecord()
	{
		bam1_t *r = b ;
		b = NULL ;
		return r ;
	}

	// Makes r the current record, so the accessors read it, and returns the previous one. Swap back before Next().
	bam1_t *SwapRecord( bam1_t *r )
	{
		bam1_t *previous = b ;
		b = r ;
		return previous ;
	}

#ifdef HTSLIB
	// Makes Next() return the records overlapping [beg, end) of chrId, in file order.
	// Needs a coordinate-sorted file with an index; returns false otherwise.
	bool QueryRegion( int chrId, int64_t beg, int64_t end )
	{
		if ( itr )
			hts_itr_destroy( itr ) ;
		itr = NULL ;
		if ( !idx )
		{
			if ( !strstr( sam_hdr_str( bHdr ), "SO:coordinate" ) )
				return false ;
			idx = sam_index_load( fpSam, fileName ) ;
			if ( !idx )
				return false ;
		}
		itr = sam_itr_queryi( idx, chrId, beg, end ) ;
		return itr != NULL ;
	}

	void ClearRegions()
	{
		if ( itr )
			hts_itr_destroy( itr ) ;
		if ( idx )
			hts_idx_destroy( idx ) ;
		itr = NULL ;
		idx = NULL ;
	}
#else
	// No index support in the samtools build.
	bool QueryRegion( int, int64_t, int64_t )
	{
		return false ;
	}
#endif

	char* GetChromName( int tid )
	{
		return bHdr->target_name[ tid ] ; 
	}

	int GetChromIdFromName( const char *s )
	{
		std::string ss( s ) ;
		if ( chrNameToId.find( ss ) != chrNameToId.end() )
			return chrNameToId[ss] ;
		
		if ( strlen(s) >= 4 )
		{
			std::string ns( s + 3 ) ;
			if ( chrNameToId.find( ns ) != chrNameToId.end() )
				return chrNameToId[ ns ] ;
		}

		std::string ns( std::string("chr") + ss) ;
		if ( chrNameToId.find( ns ) != chrNameToId.end() )
			return chrNameToId[ ns ] ;


		printf( "Unknown genome name: %s\n", s ) ;
		exit( 1 ) ;
		return 0 ;
	}

	int GetChromLength( int tid )
	{
		return bHdr->target_len[ tid ] ;
	}

	int GetChromCount()
	{
		return bHdr->n_targets ;
	}

	void GetMatePosition( int &chrId, int64_t &pos )
	{
		if ( b->core.flag & 0x8 )
		{
			chrId = -1 ;
			pos = -1 ;
		}
		else
		{
			chrId = b->core.mtid ;
			pos = b->core.mpos ; //+ 1 ;
		}
	}

	int GetRepeatPosition( int &chrId, int64_t &pos )
	{
		// Look at the CC field.
		if ( !bam_aux_get( b, "CC" ) || !bam_aux_get( b, "CP" ) )
		{
			chrId = -1 ;
			pos = -1 ;
			return 0 ;
		}
		
		std::string s( bam_aux2Z( bam_aux_get(b, "CC" ) ) ) ;
		chrId = chrNameToId[ s ] ;
		pos = bam_aux2i( bam_aux_get( b, "CP" ) ) ;// Possible error for 64bit	
		return 1 ;
	}

	void GetFileName( char *buffer )
	{
		strcpy( buffer, fileName ) ;
	}

	int GetReadLength()
	{
		return b->core.l_qseq ;
	}

	int GetRefCoverLength()
	{
		return segmentsSum ;
	}

	bool IsFirstMate()
	{
		if ( b->core.flag & 0x40 )
			return true ;
		return false ;
	}

	bool IsReverse()
	{
		if ( b->core.flag & 0x10 )	
			return true ;
		return false ;
	}

	bool IsMateReverse()
	{
		if ( b->core.flag & 0x20 )
			return true ;
		return false ;
	}

	bool IsTemplateAligned()
	{
		if ( ( b->core.flag & 0xd ) == 0xd ||
			( b->core.flag & 0x5 ) == 0x4 || b->core.tid < 0) 
			return false ;
		return true ;
	}

	bool IsAligned() 
	{
		if ( b->core.flag & 0x4 || b->core.tid < 0)
			return false ;
		return true ;
	}

	char *GetReadId()
	{
		return bam1_qname( b ) ;
	}

	bool IsUnique()
	{
		if ( bam_aux_get( b, "NH" ) )
		{
			if ( bam_aux2i( bam_aux_get( b, "NH" ) ) > 1 )
				return false ;
		}	
		if ( IsSupplementary() && GetFieldZ( (char *)"XZ" ) != NULL )
			return false ;
		return true ;
	}

	bool IsPrimary()
	{
		if ( ( b->core.flag & 0x900 ) == 0 )
			return true ;
		else
			return false ;
	}
	
	// -1:minus, 0: unknown, 1:plus
	int GetStrand()
	{
		if ( segCnt == 1 )
			return 0 ;
		if ( bam_aux_get( b, "XS" ) )
		{
			if ( bam_aux2A( bam_aux_get( b, "XS" ) ) == '-' )
				return -1 ;	
			else
				return 1 ;
		}
		else
			return 0 ;
	}

	int GetFieldI( char *f )
	{
		if ( bam_aux_get( b, f ) )
		{
			return bam_aux2i( bam_aux_get( b, f ) ) ;
		}
		return -1 ;
	}

	char *GetFieldZ( char *f )
	{
		if ( bam_aux_get( b, f ) )
		{
			return bam_aux2Z( bam_aux_get( b, f ) ) ;
		}
		return NULL ;
	}
	
	int GetNumberOfHits()
	{
		if ( bam_aux_get( b, "NH" ) )
		{
			return bam_aux2i( bam_aux_get( b, "NH" ) ) ;
		}	
		return 1 ;
	}
	
	bool IsSupplementary()
	{
		if ( ( b->core.flag & 0x800 ) == 0 )
			return false ;
		else
			return true ;
	}

	void SetAllowSupplementary( bool in )
	{ 
		allowSupplementary = in ;
	}

	void SetAllowClip( bool in )
	{
		allowClip = in ;
	}

	void GetReadSeq( char *buffer )
	{
		int i, j ;
		if ( !IsReverse() )
		{
			for ( i = 0 ; i < b->core.l_qseq ; ++i )
			{
				int bit = bam1_seqi( bam1_seq( b ), i ) ;
				switch ( bit )
				{
					case 1: buffer[i] = 'A'; break ;
					case 2: buffer[i] = 'C'; break ;
					case 4: buffer[i] = 'G'; break ;
					case 8: buffer[i] = 'T'; break ;
					default: buffer[i] = 'N' ;

				}
			}
		}
		else
		{
			for ( i = 0, j = b->core.l_qseq - 1 ; j >= 0 ; ++i, --j )
			{
				int bit = bam1_seqi( bam1_seq( b ), j ) ;
				switch ( bit )
				{
					case 1: buffer[i] = 'T'; break ;
					case 2: buffer[i] = 'G'; break ;
					case 4: buffer[i] = 'C'; break ;
					case 8: buffer[i] = 'A'; break ;
					default: buffer[i] = 'N' ;

				}
			}
		}
		buffer[i] = '\0' ;
	}

	void GetQual( char *buffer )
	{
		int i, j ;
		
		if ( !IsReverse() )
		{
			for ( i = 0 ; i < b->core.l_qseq ; ++i )
				buffer[i] = *( bam1_qual( b ) + i ) + 33 ;
		}
		else
		{
			for ( i = 0, j = b->core.l_qseq - 1 ; j >= 0 ; ++i, --j )
				buffer[i] = *( bam1_qual( b ) + j ) + 33 ;
		}
		buffer[i] = '\0' ;
	}


	bool IsGCRich( bool threshold = 0.9 )
	{
		int i = 0 ;
		int gcCnt = 0 ;
		for ( i = 0 ; i < b->core.l_qseq ; ++i )
		{
			int bit = bam1_seqi( bam1_seq( b ), i ) ;
			if ( bit == 2 || bit == 4 )
				++gcCnt ;		
		}
		if ( gcCnt >= threshold * b->core.l_qseq )
			return true ;
	}

	void GetGeneralInfo( bool stopEarly = false )
	{
		int i, k ;

		const int sampleMax = 100000 ;
		int *lens = new int[sampleMax] ;
		int *mateDiff = new int[sampleMax] ;
		int lensCnt = 0 ;
		int mateDiffCnt = 0 ;
		bool end = false ;
		int hasMateCnt = 0 ;

		while ( 1 )
		{
			while ( 1 )
			{
				if ( b )
					bam_destroy1( b ) ;
				b = bam_init1() ;

#ifdef HTSLIB
				if ( sam_read1( fpSam, bHdr, b ) <= 0 )
#else
				if ( samread( fpSam, b ) <= 0 )
#endif
				{
					end = true ;
					break ;
				}
				//if ( b->core.flag & 0xC )
				//	continue ;

				if ( ( b->core.flag & 0x900 ) == 0 )
					break ;
			}
			if ( end )
				break ;
			
			if ( lensCnt < sampleMax )
			{
				lens[ lensCnt ] = b->core.l_qseq ; 
				++lensCnt ;
			}

			if ( mateDiffCnt < sampleMax && b->core.tid == b->core.mtid 
				&& b->core.pos < b->core.mpos 
				&& IsReverse() != IsMateReverse() ) //avoid chimeric
			{
				mateDiff[ mateDiffCnt ] = b->core.mpos - b->core.pos ;
				++mateDiffCnt ;
			}

			if ( b->core.flag & 0x1 )
				++hasMateCnt ;

			++totalReadCnt ; 
			if ( totalReadCnt >= sampleMax && stopEarly )
				break ;
		}

		// Get the read length info and fragment length info
		qsort( lens, lensCnt, sizeof( int ), CompInt ) ;
		readLen = lens[ lensCnt - 1 ] ;
		
		if ( hasMateCnt >= totalReadCnt / 2 ) //mateDiffCnt > 0 )
		{
			matePaired = true ;

			qsort( mateDiff, mateDiffCnt, sizeof( int ), CompInt ) ;
			long long int sum = 0 ;
			long long int sumsq = 0 ;
			
			for ( i = 0 ; i < mateDiffCnt * 0.7 ; ++i )
			{
				sum += ( mateDiff[i] + readLen );
				sumsq += ( mateDiff[i] + readLen ) * ( mateDiff[i] + readLen ) ;
			}
			k = i ;
			fragLen = (int)( sum / k ) ;
			fragStdev = (int)sqrt( sumsq / k - fragLen * fragLen ) ;
		}
		else
		{
			fragLen = readLen ;
			fragStdev = 0 ;
		}
		//printf( "readLen = %d\nfragLen = %d, fragStdev = %d\n", readLen, fragLen, fragStdev ) ;	

		if ( hasMateCnt >= totalReadCnt / 2 && fragStdev == 0 )
			fragStdev = 1 ;

		delete[] lens ;
		delete[] mateDiff ;
	}
} ;
#endif
