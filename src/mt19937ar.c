/* 
   A C-program for MT19937, with initialization improved 2002/1/26.
   Coded by Takuji Nishimura and Makoto Matsumoto.

   Before using, initialize the state by using init_genrand(seed)  
   or init_by_array(init_key, key_length).

   Copyright (C) 1997 - 2002, Makoto Matsumoto and Takuji Nishimura,
   All rights reserved.                          
   Copyright (C) 2005, Mutsuo Saito,
   All rights reserved.                          

   Redistribution and use in source and binary forms, with or without
   modification, are permitted provided that the following conditions
   are met:

     1. Redistributions of source code must retain the above copyright
        notice, this list of conditions and the following disclaimer.

     2. Redistributions in binary form must reproduce the above copyright
        notice, this list of conditions and the following disclaimer in the
        documentation and/or other materials provided with the distribution.

     3. The names of its contributors may not be used to endorse or promote 
        products derived from this software without specific prior written 
        permission.

   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
   "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
   LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
   A PARTICULAR PURPOSE ARE DISCLAIMED.  IN NO EVENT SHALL THE COPYRIGHT OWNER OR
   CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
   EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
   PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
   PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
   LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
   NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
   SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.


   Any feedback is very welcome.
   http://www.math.sci.hiroshima-u.ac.jp/~m-mat/MT/emt.html
   email: m-mat @ math.sci.hiroshima-u.ac.jp (remove space)
*/

#include <stdio.h>
#include "mt19937ar.h"
#include "is_macros.h"

/* Period parameters */  
#define N 624
#define M 397
#define MATRIX_A 0x9908b0dfUL   /* constant vector a */
#define UPPER_MASK 0x80000000UL /* most significant w-r bits */
#define LOWER_MASK 0x7fffffffUL /* least significant r bits */

static unsigned long mt[N]; /* the array for the state vector  */
static int mti=N+1; /* mti==N+1 means mt[N] is not initialized */

/* initializes mt[N] with a seed */
/**
 @if en
 @brief Seed the MT19937 state from s.
 @param[in] s Seed. Only the low 32 bits are used.
 @details Shared MT19937 state. Serialize concurrent access, including seeding.
 @code{.c}
 libis_init_genrand(s);
 @endcode
 @see Matsumoto and Nishimura, Mersenne Twister (1998).
 @else
 @brief s で MT19937 の状態を初期化。
 @param[in] s 乱数の種。下位 32 ビットを使用する。
 @details MT19937 の状態を共有する。初期化を含め、複数スレッドからの利用時は排他制御する。
 @code{.c}
 libis_init_genrand(s);
 @endcode
 @see Matsumoto and Nishimura, Mersenne Twister (1998).
 @endif
 */
void libis_init_genrand(unsigned long s)
{
    mt[0]= s & 0xffffffffUL;
    for (mti=1; mti<N; mti++) {
        mt[mti] = 
	    (1812433253UL * (mt[mti-1] ^ (mt[mti-1] >> 30)) + mti); 
        /* See Knuth TAOCP Vol2. 3rd Ed. P.106 for multiplier. */
        /* 2002/01/09 modified by Makoto Matsumoto             */
        mt[mti] &= 0xffffffffUL;
        /* for >32 bit machines */
    }
}

/* initialize by an array with array-length */
/* init_key is the array for initializing keys */
/* key_length is its length */
/* slight change for C++, 2004/2/26 */
/**
 @if en
 @brief Seed MT19937 from a nonempty key array.
 @param[in] init_key Borrowed array of key_length words. Only the low 32 bits of each word contribute.
 @param[in] key_length Positive word count. A null key or nonpositive count triggers LIBIS_FAIL before reseeding.
 @details Shared MT19937 state. Serialize concurrent access, including seeding.
 @code{.c}
 libis_init_by_array(init_key, key_length);
 @endcode
 @see Matsumoto and Nishimura, Mersenne Twister (1998).
 @else
 @brief 正の長さ key_length の配列で MT19937 を初期化。
 @param[in] init_key 呼出側が所有する key_length 個の初期値。各要素の下位 32 ビットを使用する。
 @param[in] key_length 正の要素数。配列が NULL または要素数が 0 以下なら状態変更前に LIBIS_FAIL を呼ぶ。
 @details MT19937 の状態を共有する。初期化を含め、複数スレッドからの利用時は排他制御する。
 @code{.c}
 libis_init_by_array(init_key, key_length);
 @endcode
 @see Matsumoto and Nishimura, Mersenne Twister (1998).
 @endif
 */
void libis_init_by_array(unsigned long init_key[], int key_length)
{
    int i, j, k;
    if(!init_key || key_length<=0) LIBIS_FAIL();
    libis_init_genrand(19650218UL);
    i=1; j=0;
    k = (N>key_length ? N : key_length);
    for (; k; k--) {
        mt[i] = (mt[i] ^ ((mt[i-1] ^ (mt[i-1] >> 30)) * 1664525UL))
          + init_key[j] + j; /* non linear */
        mt[i] &= 0xffffffffUL; /* for WORDSIZE > 32 machines */
        i++; j++;
        if (i>=N) { mt[0] = mt[N-1]; i=1; }
        if (j>=key_length) j=0;
    }
    for (k=N-1; k; k--) {
        mt[i] = (mt[i] ^ ((mt[i-1] ^ (mt[i-1] >> 30)) * 1566083941UL))
          - i; /* non linear */
        mt[i] &= 0xffffffffUL; /* for WORDSIZE > 32 machines */
        i++;
        if (i>=N) { mt[0] = mt[N-1]; i=1; }
    }

    mt[0] = 0x80000000UL; /* MSB is 1; assuring non-zero initial array */ 
}

/* generates a random number on [0,0xffffffff]-interval */
/**
 @if en
 @brief Generate a 32-bit unsigned integer.
 @return Generate a 32-bit unsigned integer (unsigned long).
 @details The default seed is 5489 if the state has not been initialized. Serialize concurrent access, including seeding.
 @code{.c}
 unsigned long result = libis_genrand_int32();
 @endcode
 @see Matsumoto and Nishimura, Mersenne Twister (1998).
 @else
 @brief 符号なし32ビット整数を生成。
 @return 符号なし32ビット整数を生成（unsigned long）。
 @details 未初期化の場合は種 5489 を使用する。初期化を含め、複数スレッドからの利用時は排他制御する。
 @code{.c}
 unsigned long result = libis_genrand_int32();
 @endcode
 @see Matsumoto and Nishimura, Mersenne Twister (1998).
 @endif
 */
unsigned long libis_genrand_int32(void)
{
    unsigned long y;
    static unsigned long mag01[2]={0x0UL, MATRIX_A};
    /* mag01[x] = x * MATRIX_A  for x=0,1 */

    if (mti >= N) { /* generate N words at one time */
        int kk;

        if (mti == N+1)   /* if libis_init_genrand() has not been called, */
            libis_init_genrand(5489UL); /* a default initial seed is used */

        for (kk=0;kk<N-M;kk++) {
            y = (mt[kk]&UPPER_MASK)|(mt[kk+1]&LOWER_MASK);
            mt[kk] = mt[kk+M] ^ (y >> 1) ^ mag01[y & 0x1UL];
        }
        for (;kk<N-1;kk++) {
            y = (mt[kk]&UPPER_MASK)|(mt[kk+1]&LOWER_MASK);
            mt[kk] = mt[kk+(M-N)] ^ (y >> 1) ^ mag01[y & 0x1UL];
        }
        y = (mt[N-1]&UPPER_MASK)|(mt[0]&LOWER_MASK);
        mt[N-1] = mt[M-1] ^ (y >> 1) ^ mag01[y & 0x1UL];

        mti = 0;
    }
  
    y = mt[mti++];

    /* Tempering */
    y ^= (y >> 11);
    y ^= (y << 7) & 0x9d2c5680UL;
    y ^= (y << 15) & 0xefc60000UL;
    y ^= (y >> 18);

    return y;
}

/* generates a random number on [0,0x7fffffff]-interval */
/**
 @if en
 @brief Generate an integer in [0, 2^31−1].
 @return Generate an integer in [0, 2^31−1] (long).
 @details The default seed is 5489 if the state has not been initialized. Serialize concurrent access, including seeding.
 @code{.c}
 long result = libis_genrand_int31();
 @endcode
 @see Matsumoto and Nishimura, Mersenne Twister (1998).
 @else
 @brief 区間 [0, 2^31−1] の整数を生成。
 @return 区間 [0, 2^31−1] の整数を生成（long）。
 @details 未初期化の場合は種 5489 を使用する。初期化を含め、複数スレッドからの利用時は排他制御する。
 @code{.c}
 long result = libis_genrand_int31();
 @endcode
 @see Matsumoto and Nishimura, Mersenne Twister (1998).
 @endif
 */
long libis_genrand_int31(void)
{
    return (long)(libis_genrand_int32()>>1);
}

/* generates a random number on [0,1]-real-interval */
/**
 @if en
 @brief Generate a double in [0,1].
 @return Generate a double in [0,1] (double).
 @details The default seed is 5489 if the state has not been initialized. Serialize concurrent access, including seeding.
 @code{.c}
 double result = libis_genrand_real1();
 @endcode
 @see Matsumoto and Nishimura, Mersenne Twister (1998).
 @else
 @brief 閉区間 [0,1] の倍精度乱数を生成。
 @return 閉区間 [0,1] の倍精度乱数を生成（double）。
 @details 未初期化の場合は種 5489 を使用する。初期化を含め、複数スレッドからの利用時は排他制御する。
 @code{.c}
 double result = libis_genrand_real1();
 @endcode
 @see Matsumoto and Nishimura, Mersenne Twister (1998).
 @endif
 */
double libis_genrand_real1(void)
{
    return libis_genrand_int32()*(1.0/4294967295.0);
    /* divided by 2^32-1 */ 
}

/* generates a random number on [0,1)-real-interval */
/**
 @if en
 @brief Generate a double in [0,1).
 @return Generate a double in [0,1) (double).
 @details The default seed is 5489 if the state has not been initialized. Serialize concurrent access, including seeding.
 @code{.c}
 double result = libis_genrand_real2();
 @endcode
 @see Matsumoto and Nishimura, Mersenne Twister (1998).
 @else
 @brief 半開区間 [0,1) の倍精度乱数を生成。
 @return 半開区間 [0,1) の倍精度乱数を生成（double）。
 @details 未初期化の場合は種 5489 を使用する。初期化を含め、複数スレッドからの利用時は排他制御する。
 @code{.c}
 double result = libis_genrand_real2();
 @endcode
 @see Matsumoto and Nishimura, Mersenne Twister (1998).
 @endif
 */
double libis_genrand_real2(void)
{
    return libis_genrand_int32()*(1.0/4294967296.0);
    /* divided by 2^32 */
}

/* generates a random number on (0,1)-real-interval */
/**
 @if en
 @brief Generate a double in (0,1).
 @return Generate a double in (0,1) (double).
 @details The default seed is 5489 if the state has not been initialized. Serialize concurrent access, including seeding.
 @code{.c}
 double result = libis_genrand_real3();
 @endcode
 @see Matsumoto and Nishimura, Mersenne Twister (1998).
 @else
 @brief 開区間 (0,1) の倍精度乱数を生成。
 @return 開区間 (0,1) の倍精度乱数を生成（double）。
 @details 未初期化の場合は種 5489 を使用する。初期化を含め、複数スレッドからの利用時は排他制御する。
 @code{.c}
 double result = libis_genrand_real3();
 @endcode
 @see Matsumoto and Nishimura, Mersenne Twister (1998).
 @endif
 */
double libis_genrand_real3(void)
{
  return ((((double)1.0)*libis_genrand_int32()) + 0.5)*(1.0/4294967296.0);
    /* divided by 2^32 */
}

/* generates a random number on [0,1) with 53-bit resolution*/
/**
 @if en
 @brief Combine two draws into a 53-bit value in [0,1).
 @return Combine two draws into a 53-bit value in [0,1) (double).
 @details The default seed is 5489 if the state has not been initialized. Serialize concurrent access, including seeding.
 @code{.c}
 double result = libis_genrand_res53();
 @endcode
 @see Matsumoto and Nishimura, Mersenne Twister (1998).
 @else
 @brief 二つの乱数から [0,1) の53ビット値を生成。
 @return 二つの乱数から [0,1) の53ビット値を生成（double）。
 @details 未初期化の場合は種 5489 を使用する。初期化を含め、複数スレッドからの利用時は排他制御する。
 @code{.c}
 double result = libis_genrand_res53();
 @endcode
 @see Matsumoto and Nishimura, Mersenne Twister (1998).
 @endif
 */
double libis_genrand_res53(void)
{ 
    unsigned long a=libis_genrand_int32()>>5, b=libis_genrand_int32()>>6;
    return(a*67108864.0+b)*(1.0/9007199254740992.0); 
} 
/* These real versions are due to Isaku Wada, 2002/01/09 added */
