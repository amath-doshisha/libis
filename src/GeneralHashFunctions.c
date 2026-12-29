/*
 **************************************************************************
 *                                                                        *
 *          General Purpose Hash Function Algorithms Library              *
 *                                                                        *
 * Author: Arash Partow - 2002                                            *
 * URL: http://www.partow.net                                             *
 * URL: http://www.partow.net/programming/hashfunctions/index.html        *
 *                                                                        *
 * Copyright notice:                                                      *
 * Free use of the General Purpose Hash Function Algorithms Library is    *
 * permitted under the guidelines and in accordance with the MIT License. *
 * http://www.opensource.org/licenses/MIT                                 *
 *                                                                        *
 **************************************************************************

 * MIT License
 *
 * Copyright (c) 2002 Arash Partow
 *
 * Permission is hereby granted, free of charge, to any person obtaining a
 * copy of this software and
 * associated documentation files (the "Software"), to deal in the Software
 * without restriction, including
 * without limitation the rights to use, copy, modify, merge, publish,
 * distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the
 * following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial
 * portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT
 * LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR
 * PURPOSE AND NONINFRINGEMENT. IN NO
 * EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM,
 * DAMAGES OR OTHER LIABILITY, WHETHER
 * IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
 * CONNECTION WITH THE SOFTWARE OR THE
 * USE OR OTHER DEALINGS IN THE SOFTWARE.
 */


#include <string.h>
#include "GeneralHashFunctions.h"


/**
 @if en
 @brief Compute RSHash over the bytes preceding NUL.
 @param[in] str Borrowed NUL-terminated text.
 @return Compute RSHash over the bytes preceding NUL (unsigned int).
 @details Uses unsigned integer arithmetic. No allocation or rounding. Supply a non-null string with length representable by unsigned int. Return expressions include `hash`.
 @code{.c}
 unsigned int result = RSHash(str);
 @endcode
 @see GeneralHashFunctions.h
 @else
 @brief NUL の手前までの文字列に RSHash を適用。
 @param[in] str 借用する NUL 終端文字列。
 @return NUL の手前までの文字列に RSHash を適用（unsigned int）。
 @details 符号なし整数演算。確保・丸めなし。長さが unsigned int で表現できる非 NULL の文字列を渡す。 戻り式の例は `hash`。
 @code{.c}
 unsigned int result = RSHash(str);
 @endcode
 @see GeneralHashFunctions.h
 @endif
 */
unsigned int RSHash(const char *str)
{
   const unsigned int len = (unsigned int)strlen(str);
   unsigned int b    = 378551;
   unsigned int a    = 63689;
   unsigned int hash = 0;
   unsigned int i    = 0;

   for(i = 0; i < len; str++, i++)
   {
      hash = hash * a + (*str);
      a    = a * b;
   }

   return hash;
}
/* End Of RS Hash Function */


/**
 @if en
 @brief Compute JSHash over the bytes preceding NUL.
 @param[in] str Borrowed NUL-terminated text.
 @return Compute JSHash over the bytes preceding NUL (unsigned int).
 @details Uses unsigned integer arithmetic. No allocation or rounding. Supply a non-null string with length representable by unsigned int. Return expressions include `hash`.
 @code{.c}
 unsigned int result = JSHash(str);
 @endcode
 @see GeneralHashFunctions.h
 @else
 @brief NUL の手前までの文字列に JSHash を適用。
 @param[in] str 借用する NUL 終端文字列。
 @return NUL の手前までの文字列に JSHash を適用（unsigned int）。
 @details 符号なし整数演算。確保・丸めなし。長さが unsigned int で表現できる非 NULL の文字列を渡す。 戻り式の例は `hash`。
 @code{.c}
 unsigned int result = JSHash(str);
 @endcode
 @see GeneralHashFunctions.h
 @endif
 */
unsigned int JSHash(const char *str)
{
   const unsigned int len = (unsigned int)strlen(str);
   unsigned int hash = 1315423911;
   unsigned int i    = 0;

   for(i = 0; i < len; str++, i++)
   {
      hash ^= ((hash << 5) + (*str) + (hash >> 2));
   }

   return hash;
}
/* End Of JS Hash Function */


/**
 @if en
 @brief Compute PJWHash over the bytes preceding NUL.
 @param[in] str Borrowed NUL-terminated text.
 @return Compute PJWHash over the bytes preceding NUL (unsigned int).
 @details Uses unsigned integer arithmetic. No allocation or rounding. Supply a non-null string with length representable by unsigned int. Return expressions include `hash`.
 @code{.c}
 unsigned int result = PJWHash(str);
 @endcode
 @see GeneralHashFunctions.h
 @else
 @brief NUL の手前までの文字列に PJWHash を適用。
 @param[in] str 借用する NUL 終端文字列。
 @return NUL の手前までの文字列に PJWHash を適用（unsigned int）。
 @details 符号なし整数演算。確保・丸めなし。長さが unsigned int で表現できる非 NULL の文字列を渡す。 戻り式の例は `hash`。
 @code{.c}
 unsigned int result = PJWHash(str);
 @endcode
 @see GeneralHashFunctions.h
 @endif
 */
unsigned int PJWHash(const char *str)
{
   const unsigned int len = (unsigned int)strlen(str);
   const unsigned int BitsInUnsignedInt = (unsigned int)(sizeof(unsigned int) * 8);
   const unsigned int ThreeQuarters     = (unsigned int)((BitsInUnsignedInt  * 3) / 4);
   const unsigned int OneEighth         = (unsigned int)(BitsInUnsignedInt / 8);
   const unsigned int HighBits          = (unsigned int)(0xFFFFFFFF) << (BitsInUnsignedInt - OneEighth);
   unsigned int hash              = 0;
   unsigned int test              = 0;
   unsigned int i                 = 0;

   for(i = 0; i < len; str++, i++)
   {
      hash = (hash << OneEighth) + (*str);

      if((test = hash & HighBits)  != 0)
      {
         hash = (( hash ^ (test >> ThreeQuarters)) & (~HighBits));
      }
   }

   return hash;
}
/* End Of  P. J. Weinberger Hash Function */


/**
 @if en
 @brief Compute ELFHash over the bytes preceding NUL.
 @param[in] str Borrowed NUL-terminated text.
 @return Compute ELFHash over the bytes preceding NUL (unsigned int).
 @details Uses unsigned integer arithmetic. No allocation or rounding. Supply a non-null string with length representable by unsigned int. Return expressions include `hash`.
 @code{.c}
 unsigned int result = ELFHash(str);
 @endcode
 @see GeneralHashFunctions.h
 @else
 @brief NUL の手前までの文字列に ELFHash を適用。
 @param[in] str 借用する NUL 終端文字列。
 @return NUL の手前までの文字列に ELFHash を適用（unsigned int）。
 @details 符号なし整数演算。確保・丸めなし。長さが unsigned int で表現できる非 NULL の文字列を渡す。 戻り式の例は `hash`。
 @code{.c}
 unsigned int result = ELFHash(str);
 @endcode
 @see GeneralHashFunctions.h
 @endif
 */
unsigned int ELFHash(const char *str)
{
   const unsigned int len = (unsigned int)strlen(str);
   unsigned int hash = 0;
   unsigned int x    = 0;
   unsigned int i    = 0;

   for(i = 0; i < len; str++, i++)
   {
      hash = (hash << 4) + (*str);
      if((x = hash & 0xF0000000L) != 0)
      {
         hash ^= (x >> 24);
      }
      hash &= ~x;
   }

   return hash;
}
/* End Of ELF Hash Function */


/**
 @if en
 @brief Compute BKDRHash over the bytes preceding NUL.
 @param[in] str Borrowed NUL-terminated text.
 @return Compute BKDRHash over the bytes preceding NUL (unsigned int).
 @details Uses unsigned integer arithmetic. No allocation or rounding. Supply a non-null string with length representable by unsigned int. Return expressions include `hash`.
 @code{.c}
 unsigned int result = BKDRHash(str);
 @endcode
 @see GeneralHashFunctions.h
 @else
 @brief NUL の手前までの文字列に BKDRHash を適用。
 @param[in] str 借用する NUL 終端文字列。
 @return NUL の手前までの文字列に BKDRHash を適用（unsigned int）。
 @details 符号なし整数演算。確保・丸めなし。長さが unsigned int で表現できる非 NULL の文字列を渡す。 戻り式の例は `hash`。
 @code{.c}
 unsigned int result = BKDRHash(str);
 @endcode
 @see GeneralHashFunctions.h
 @endif
 */
unsigned int BKDRHash(const char *str)
{
   const unsigned int len = (unsigned int)strlen(str);
   unsigned int seed = 131; /* 31 131 1313 13131 131313 etc.. */
   unsigned int hash = 0;
   unsigned int i    = 0;

   for(i = 0; i < len; str++, i++)
   {
      hash = (hash * seed) + (*str);
   }

   return hash;
}
/* End Of BKDR Hash Function */


/**
 @if en
 @brief Compute SDBMHash over the bytes preceding NUL.
 @param[in] str Borrowed NUL-terminated text.
 @return Compute SDBMHash over the bytes preceding NUL (unsigned int).
 @details Uses unsigned integer arithmetic. No allocation or rounding. Supply a non-null string with length representable by unsigned int. Return expressions include `hash`.
 @code{.c}
 unsigned int result = SDBMHash(str);
 @endcode
 @see GeneralHashFunctions.h
 @else
 @brief NUL の手前までの文字列に SDBMHash を適用。
 @param[in] str 借用する NUL 終端文字列。
 @return NUL の手前までの文字列に SDBMHash を適用（unsigned int）。
 @details 符号なし整数演算。確保・丸めなし。長さが unsigned int で表現できる非 NULL の文字列を渡す。 戻り式の例は `hash`。
 @code{.c}
 unsigned int result = SDBMHash(str);
 @endcode
 @see GeneralHashFunctions.h
 @endif
 */
unsigned int SDBMHash(const char *str)
{
   const unsigned int len = (unsigned int)strlen(str);
   unsigned int hash = 0;
   unsigned int i    = 0;

   for(i = 0; i < len; str++, i++)
   {
      hash = (*str) + (hash << 6) + (hash << 16) - hash;
   }

   return hash;
}
/* End Of SDBM Hash Function */


/**
 @if en
 @brief Compute DJBHash over the bytes preceding NUL.
 @param[in] str Borrowed NUL-terminated text.
 @return Compute DJBHash over the bytes preceding NUL (unsigned int).
 @details Uses unsigned integer arithmetic. No allocation or rounding. Supply a non-null string with length representable by unsigned int. Return expressions include `hash`.
 @code{.c}
 unsigned int result = DJBHash(str);
 @endcode
 @see GeneralHashFunctions.h
 @else
 @brief NUL の手前までの文字列に DJBHash を適用。
 @param[in] str 借用する NUL 終端文字列。
 @return NUL の手前までの文字列に DJBHash を適用（unsigned int）。
 @details 符号なし整数演算。確保・丸めなし。長さが unsigned int で表現できる非 NULL の文字列を渡す。 戻り式の例は `hash`。
 @code{.c}
 unsigned int result = DJBHash(str);
 @endcode
 @see GeneralHashFunctions.h
 @endif
 */
unsigned int DJBHash(const char *str)
{
   const unsigned int len = (unsigned int)strlen(str);
   unsigned int hash = 5381;
   unsigned int i    = 0;

   for(i = 0; i < len; str++, i++)
   {
      hash = ((hash << 5) + hash) + (*str);
   }

   return hash;
}
/* End Of DJB Hash Function */


/**
 @if en
 @brief Compute DEKHash over the bytes preceding NUL.
 @param[in] str Borrowed NUL-terminated text.
 @return Compute DEKHash over the bytes preceding NUL (unsigned int).
 @details Uses unsigned integer arithmetic. No allocation or rounding. Supply a non-null string with length representable by unsigned int. Return expressions include `hash`.
 @code{.c}
 unsigned int result = DEKHash(str);
 @endcode
 @see GeneralHashFunctions.h
 @else
 @brief NUL の手前までの文字列に DEKHash を適用。
 @param[in] str 借用する NUL 終端文字列。
 @return NUL の手前までの文字列に DEKHash を適用（unsigned int）。
 @details 符号なし整数演算。確保・丸めなし。長さが unsigned int で表現できる非 NULL の文字列を渡す。 戻り式の例は `hash`。
 @code{.c}
 unsigned int result = DEKHash(str);
 @endcode
 @see GeneralHashFunctions.h
 @endif
 */
unsigned int DEKHash(const char *str)
{
   const unsigned int len = (unsigned int)strlen(str);
   unsigned int hash = len;
   unsigned int i    = 0;

   for(i = 0; i < len; str++, i++)
   {
      hash = ((hash << 5) ^ (hash >> 27)) ^ (*str);
   }
   return hash;
}
/* End Of DEK Hash Function */


/**
 @if en
 @brief Compute BPHash over the bytes preceding NUL.
 @param[in] str Borrowed NUL-terminated text.
 @return Compute BPHash over the bytes preceding NUL (unsigned int).
 @details Uses unsigned integer arithmetic. No allocation or rounding. Supply a non-null string with length representable by unsigned int. Return expressions include `hash`.
 @code{.c}
 unsigned int result = BPHash(str);
 @endcode
 @see GeneralHashFunctions.h
 @else
 @brief NUL の手前までの文字列に BPHash を適用。
 @param[in] str 借用する NUL 終端文字列。
 @return NUL の手前までの文字列に BPHash を適用（unsigned int）。
 @details 符号なし整数演算。確保・丸めなし。長さが unsigned int で表現できる非 NULL の文字列を渡す。 戻り式の例は `hash`。
 @code{.c}
 unsigned int result = BPHash(str);
 @endcode
 @see GeneralHashFunctions.h
 @endif
 */
unsigned int BPHash(const char *str)
{
   const unsigned int len = (unsigned int)strlen(str);
   unsigned int hash = 0;
   unsigned int i    = 0;
   for(i = 0; i < len; str++, i++)
   {
      hash = hash << 7 ^ (*str);
   }

   return hash;
}
/* End Of BP Hash Function */


/**
 @if en
 @brief Compute FNVHash over the bytes preceding NUL.
 @param[in] str Borrowed NUL-terminated text.
 @return Compute FNVHash over the bytes preceding NUL (unsigned int).
 @details Uses unsigned integer arithmetic. No allocation or rounding. Supply a non-null string with length representable by unsigned int. Return expressions include `hash`.
 @code{.c}
 unsigned int result = FNVHash(str);
 @endcode
 @see GeneralHashFunctions.h
 @else
 @brief NUL の手前までの文字列に FNVHash を適用。
 @param[in] str 借用する NUL 終端文字列。
 @return NUL の手前までの文字列に FNVHash を適用（unsigned int）。
 @details 符号なし整数演算。確保・丸めなし。長さが unsigned int で表現できる非 NULL の文字列を渡す。 戻り式の例は `hash`。
 @code{.c}
 unsigned int result = FNVHash(str);
 @endcode
 @see GeneralHashFunctions.h
 @endif
 */
unsigned int FNVHash(const char *str)
{
   const unsigned int len = (unsigned int)strlen(str);
   const unsigned int fnv_prime = 0x811C9DC5;
   unsigned int hash      = 0;
   unsigned int i         = 0;

   for(i = 0; i < len; str++, i++)
   {
      hash *= fnv_prime;
      hash ^= (*str);
   }

   return hash;
}
/* End Of FNV Hash Function */


/**
 @if en
 @brief Compute APHash over the bytes preceding NUL.
 @param[in] str Borrowed NUL-terminated text.
 @return Compute APHash over the bytes preceding NUL (unsigned int).
 @details Uses unsigned integer arithmetic. No allocation or rounding. Supply a non-null string with length representable by unsigned int. Return expressions include `hash`.
 @code{.c}
 unsigned int result = APHash(str);
 @endcode
 @see GeneralHashFunctions.h
 @else
 @brief NUL の手前までの文字列に APHash を適用。
 @param[in] str 借用する NUL 終端文字列。
 @return NUL の手前までの文字列に APHash を適用（unsigned int）。
 @details 符号なし整数演算。確保・丸めなし。長さが unsigned int で表現できる非 NULL の文字列を渡す。 戻り式の例は `hash`。
 @code{.c}
 unsigned int result = APHash(str);
 @endcode
 @see GeneralHashFunctions.h
 @endif
 */
unsigned int APHash(const char *str)
{
   const unsigned int len = (unsigned int)strlen(str);
   unsigned int hash = 0xAAAAAAAA;
   unsigned int i    = 0;

   for(i = 0; i < len; str++, i++)
   {
      hash ^= ((i & 1) == 0) ? (  (hash <<  7) ^ (*str) * (hash >> 3)) :
                               (~((hash << 11) + ((*str) ^ (hash >> 5))));
   }

   return hash;
}
/* End Of AP Hash Function */
