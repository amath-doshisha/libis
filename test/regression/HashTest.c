/*
 **************************************************************************
 *                                                                        *
 *           General Purpose Hash Function Algorithms Test                *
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


#include <stdio.h>
#include <stdlib.h>

#include "GeneralHashFunctions.h"


int main(void)
{
   char* key = "abcdefghijklmnopqrstuvwxyz1234567890";

   printf("General Purpose Hash Function Algorithms Test\n");
   printf("By Arash Partow - 2002         \n");
   printf("Key:                         %s\n",key);
   printf(" 1. RS-Hash Function Value:   %u\n",libis_rs_hash(key));
   printf(" 2. JS-Hash Function Value:   %u\n",libis_js_hash(key));
   printf(" 3. PJW-Hash Function Value:  %u\n",libis_pjw_hash(key));
   printf(" 4. ELF-Hash Function Value:  %u\n",libis_elf_hash(key));
   printf(" 5. BKDR-Hash Function Value: %u\n",libis_bkdr_hash(key));
   printf(" 6. SDBM-Hash Function Value: %u\n",libis_sdbm_hash(key));
   printf(" 7. DJB-Hash Function Value:  %u\n",libis_djb_hash(key));
   printf(" 8. DEK-Hash Function Value:  %u\n",libis_dek_hash(key));
   printf(" 9. BP-Hash Function Value:   %u\n",libis_bp_hash(key));
   printf("10. FNV-Hash Function Value:  %u\n",libis_fnv_hash(key));
   printf("11. AP-Hash Function Value:   %u\n",libis_ap_hash(key));

   return 0;
}
