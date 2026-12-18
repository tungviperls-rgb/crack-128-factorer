#!/usr/bin/env python3
"""Factor up to 128 integers (< 2**62) into sorted prime factors.

Pipeline, ordered so prime-heavy inputs pay almost nothing beyond the
primality proof itself:

  1. Strip prime factors <= 1000 with one gcd against their primorial
     per number.  A remaining piece <= 10**6 is then prime outright.
  2. Primality is exact below 2**64: deterministic Miller-Rabin with
     the smallest proven base set for the size below 5.6e13, and the
     Baillie-PSW test above it (strong Miller-Rabin base 2 plus a
     strong Lucas test with Selfridge parameters, evaluated with a
     V-only Lucas chain; no counterexample exists below 2**64).
  3. Hard composites are split in balanced CRT batches of up to six
     numbers (moduli multiplied together, so one Python-level loop
     advances several numbers at once; batch sizes differ by at most
     one, so no batch degenerates to a single slow modulus):
       - a short Fermat probe for close factor pairs, plus a cube
         check for prime cubes;
       - Pollard's p-1 method, bounds scaled to the batch size.
         Stage 1 applies the lcm exponent in checkpoint ratios with
         a gcd after each checkpoint, so solved members leave the
         modulus early; stage 2 walks the primes in (B1, B2] via
         prime gaps with a batch gcd every 64 primes;
       - Brent's Pollard rho with a batch gcd every 128 steps.
     Solved members are divided out of the batch modulus as soon as
     they are found, and pieces are reclassified until every piece
     is prime.

Reads /input/<id>.in -> /output/<id>.out for every input file; with
no /input/*.in present, falls back to stdin -> stdout.  The first
integer is the count N, followed by N integers; each output line
lists the prime factors in ascending order, space-separated.
"""

import os
import sys
from itertools import compress
from math import gcd, isqrt, prod


def _primes_upto(limit):
    """All primes <= limit, via an odd-only sieve."""
    size = (limit + 1) // 2
    sieve = bytearray(b"\x01") * size
    sieve[0] = 0
    for i in range(3, isqrt(limit) + 1, 2):
        if sieve[i // 2]:
            start = i * i // 2
            sieve[start:size:i] = b"\x00" * ((size - 1 - start) // i + 1)
    return [2] + list(compress(range(3, limit + 1, 2), sieve[1:]))


_SMALL_PRIMES = _primes_upto(1000)
_PRIMORIAL = prod(_SMALL_PRIMES)

# Deterministic Miller-Rabin base sets by size (each bound is the
# first composite passing that set, so the set is exact strictly
# below its bound).  Above the last bound Baillie-PSW runs.
_MR_TIERS = (
    (4759123141, (2, 7, 61)),
    (55245642489451, (2, 141889084524735, 1199124725622454117,
                      11096072698276303650)),
)

# Pollard p-1 bounds by batch size in bits: (min_bits, B1, B2).
# Rho is already cheap when the smallest factor must be small, so
# batches below 40 bits skip p-1 entirely, and medium batches get
# narrower bounds instead of paying a full stage-2 walk per batch.
_PM1_BOUNDS = ((56, 2000, 40000), (48, 1000, 20000), (40, 500, 8000))
_GROUP = 6
_RHO_BATCH = 128
_FERMAT_STEPS = 48

# Lazily built p-1 data, cached across batches:
#   B1 -> tuple of stage-1 checkpoint exponent ratios
#   (B1, B2) -> (first prime > B1, gaps between consecutive primes)
_pm1_ratios_cache = {}
_stage2_cache = {}

# Tuned bounds for large batches: B1 = 3000, B2 = 100000 captures
# materially more semiprimes before rho than 2000/40000 (measured
# across several 128-semiprime and hidden-typical sets), and the
# stage data for those bounds is hardcoded below in compressed form
# so no sieve runs at startup: the stage-1 checkpoint ratios as hex
# integers, and the stage-2 prime gaps as bytes of gap // 2 + 35.
_PM1_BOUNDS = ((56, 3000, 100000), (48, 1000, 20000), (40, 500, 8000))
_pm1_ratios_cache[3000] = (
    0xd474c2d4b7330cfeb00f3a1574d81ab823102ec91693c48d9845eb359c0da8609477df49598d1d838c8bb315a5add55bb193f4f790e6ec892e4779986fefd0b8ce5273a38952ee050f1dc5dda487cf80484dd0af21644a26fd100,
    0x48487fe8a3201ea3f39f737ad7b477397ce555539ec16d23e39319aff02d6d2b8d5db0baf5a9dd3ea2d5e8b6c5b205c33e451150a62c9d412b9b196f4eb6a704b34073af75aa7884521d2afb45860dc2775ef4d6473bbc0d25a,
    0xb260c7d25a38a59a26c2f0ba2f50e4514b1a74b31db385b2a4154b3d95d4ea24683389c69f5db5acece769b1067a7238b98f857b21927ae9d42bedc55bfd5ae3650f44fb72d99160a8d06e443c747a342d0a9aff32086cadc11a3c41b6f576a10c2422737844dfc1f535cef92dda68f6923c57b4a1619d328efb8e4e5eb165a1d88a1f79b76c65813f3da06e1b45997606d585589a195684573d4c14c34be741a933a7cb467ac720a5337a19a1de461b922acf72,
    0x1369c6ac3c26cf67c6ee26a8b97990786daed146fa2646df20e18e1196234a2e420b5a0eb763c357a72c9e6b54124e941080cdd124ba8cfc9f16f05e786929cf9fa0f021ba6284ef05c57173aec66c6168be415a8939e18e9b21d3078bd0a714a98cb908995e527f52c18bb647700a70194c08154f22003550b9c905c699fa6672581473b03d90b09af5db76d0e31ffc8f7ce916a7e0d2077336845397accfa02f76cb5f10ad73a77daa8c7a3987526ca45514818032,
)
_STAGE2_GAPS_3000_100000 = (
    b"('%*%')&)%&-($+0%$)&%)&'%'.$%$)1$&&&%&$)%)$($+$+&-+'%$%$.')&($%&$&($)($(*&%&'&&+)$%*&%'('&&.&$(*%&,$"
    b"(*%$(*%',%&$%&$)%-.)$%&&$&.$&+&)$&)+$%&*%$,/(&$($($(&$($(&'2($('&(,&))$,&%&&,$(*&%$%/$)&+'&&,+$%&$&&"
    b"(&)),$&%,'/%$%&$)%*2(&)*&()$%&'&($%*&&%&$($+)',%&)$&&&1&*%'('),%$%/)&$+&&*(*%2&&&'&%$)&%$&.&$%,$%)$&"
    b"%0&&%'(3+$&%$%$(*&%'(&-%$&2%'(&&'&)%&$&%&$($+&-%)*1&-%,'&%&*&&($()'($(')(/$%'&%',(&&$&()$(&&&'&(&$&&"
    b"&('/&.$,%'(2',%$(&$&%,'),+&$)&($($&(*%/$+$($(-%$%'+&&$)+'%&2$($&%&&'&%)&')%*)(/&)&$.',(&*%$&('&%&2*("
    b"$)($+$,/,&+,&$,%&$('(&&'%&$($)%&&$)%*,%&-%'&%'%*&%*)%$2%/&&))*&%$%,&)'&%)$)2+$&.*&()&$%'(&&/*&%'),($"
    b"($%&-&%*%$%*&)/(&'($2%&$)%*&4)'&($%-('+$(*%$)&+&'%'%&'&&)&%&&',%-%)$(&$()$%-&2&%'()&$1$&%$+)$&('/)&,"
    b"&%*&%)'&)%&)&)$+-%$(,'%*%$&.&*&&(&$($%$.$%&&)&*()&'%5*)&%&$)&)+$('.$)&%&,$)&%)'&)%&)&$))%*&+&$(',&4$"
    b"1$.&$()$&%'.&$('%&'%),)-%&&'%$+)$('($%&*).'1$%-%$%*()$)+$1'.'%&&*%')&&%-%,$)&%&*,('(3&(&&$&+&$)&1$('"
    b"+&'&(/-($($)%&-%$),($($%-+0%'&%)&'))&%'.$+*(&))*&%-%)&$&&+'.$1'&%-%)/-%'($+$))4$%&)&&'&%$&/%-(&&*%&&"
    b"$)&($(&-%0%$&.$/%&$%&/&'%$4&'+)$($(&'%').&*%0%$)('%')%*&+&'%&&'&()$&&+'&&)($&,%&&&),'&(',%*&,('()$&)"
    b")5%&'%&$%,)&'&&%,$%$/%&&*2&%&)&-%'%'&&%2$()'('/&)%*%&$1*+$)&%-(&&&'()*(*+*(*&+&'&+-($&%$%)$($&.&$%,'"
    b"('.$(,*%$%,$%&'($2%2$($,%,&*($%-5&%&*%-(*.&$2)(,$%*&.,$)&%'%'&($),(*+*%&&$&%$1$1&$%&*%)*+*%&'&%&&&'%"
    b"'%*+'&%)'+$('%&0&('%&)*2%*.')%&'(&*(&$())*&&,(&',%&$&($('&&($,($)%&'()*)%'(&&-%*+*('()$,&)()$%$)&%'%"
    b"9%$%$()&&*%&&&'&5,%&$)&&&%*.)$,(&0/%$%$%*%&&'+)$8%$%/&&$,%*&1,*&()$&)2&%&&*%$/%&&0(,&'&&2%))$+$&%),$"
    b"&%0)&)%//)&$)1'%&)$,&%&&-+$&&,(&$%'&&/+&'(&*.'+&$)%$.',4$&,%&&'(',&%$%'+$))&,%&&&$&)(-),%&$+$(*%2$()"
    b"$/&+'($).&$+-($)),()&$($&(,$)&%&$/1$%$($+)'.$&%$(&-)(')&&&%,$%),$)&%$+))*%',%)*&&%'&%-)(*%$+$)2%&/-/"
    b"(')()&))&'+*&%&5-(2)$%$1)*&.'%,&*,%&$&4,$+&,$/%$&)&)('&+)'(*7&$&%)*%$%$%'&(&&$&&&)&/($(&)&&*&&=-&($("
    b"'())$&%*+')&.$('&.$.&'())$(&)$%*($&,%)',)&&%&&*%$))%&,,)$+)',(0%&'&&%$(-%&'%-($4$%/$))(&$)2&)+)$.,)*"
    b"($))%$%&)$+,$7'+&'($%,'(')%,$,($%$%'1$&.)&*,%&'&&('%$,(&-.'&2%$%,&2$%'&%&)*4*&%$&%*%$&1$%&'($($($%2$"
    b"))(,)*($)&(&*)%*%,$('%'(),,'&,+*&&(*%&$))%&&)$+$)&%*&%$),%5,))$%$%')%5&,$)(&)/'&&+)$,(-($&,%$7&$+$%'"
    b",()&$('%&)$(,'&%-%&5&$(&/&*+&,$(-('&%&$($)%$%'(&),*)+'&+'%$&,/,()$%*(&&&,)$1,*+)*/).&$('%$%*)&%&*%$%"
    b"2&$&($2.$%&'&&+))&'%$/)%&'&&($&)1*&%)'&)%&*&)(&&'&&%$%')%*,($+&-&('%25)'.)$&)+&&$,%0%',('(&*%-.,)'1)"
    b"&&'&)/+*%*)&()-&%',),($%-(*%&$(/,$%-+*(*&%&-&(&$)&2('&%&'7$%$),%&'(&,,$)+'&%&&$=*%-+$%&)$&))&%*(&&*("
    b"*+'&)%'.&$,.&$,&+*(&)$&%',)+$%*%'))2+'%$&.)'(&&&*&,()$($%0%)'%,'(*+&&'(&'&)(-('%)0,%),&2&'&.)$%&&$($"
    b"%&&$&.,&,)')&()$+$($(,&-%$&.&&,&*)+$&&%*)%$,+5)&*1$)&)&%$+2'/&2($,%&)'.$&.,$($(2$1&*+&-+$&%3%$%&$)%&"
    b"&)$&%&'&%-%3('+$.$%&'&+*%,'%-&))&($($)1),$,('(;$%&'($(2$5&(&$,%&'+*+&*%-%&$()$&)&&%)$&%)&'%$&,(&')&."
    b"$&),%*&%-&+'%'.')&&+),2'%$%&0%*/.&$&(&*&&)(&$)()',,(&'+&&'+-%$($()&'&(-(,0%&2$%'&)),%'.&$)4&,)&$1*+*"
    b"%*)%&&$5%&-)/&.$+,)),$&&&%&*%$.')&(&'),)&($.*&&%,&-.$)/%,,$.$%)')(*%$,+6&&&)(&)'&%&*2&('.&')($($&($("
    b"),-&%'.&&2&*&))&($(2$+'%$&,%$&%0%'&($%&'%&2)$&&%-.'%$%G'%'.$%*($%-&(,&-+&'&%-).$%$)(,$.&,2$(*('+<&('"
    b"()&,$.&$%&'&&(,$.$+*(&$)(-%*&%5$%&)$%*)&%&$&%-($(&)$/))&&%/$%/$&%&'+&$()*&4&*&%$2.'%&'%$1$&%0,.$&+&$"
    b"+)$)%&&*(&')%,$('+&&2$(,$('%')/7$)(&)$)%$%&,*)&%*2%'('&(,'%*+&'%&$($)%$%&'%&3/(',($&($%,&)$+$.&&',%,"
    b")'&%-&2.)$&,%B%$)&($))1$%*.&$&&(*%$(&'(*(&$).,'(,)$)%)$($&,&&4&$)%&,,$+&&'&(,'('($%,0).$%$.&&*+&-()$"
    b",8%/$&()$&('%&))'%&)2-&/&()$(-&&%)*(,)'&)%*($)2+$)&%$%&0%,$%&*>&=$+&&)0%$&.&$))&(,$))(,)&'&(&'%$%-/&"
    b"&(*($.&*(0%,'))()&'+&'&&.$(-(&9,&($%&*%0%$)('%')%)'.'&(,&&'&)%',()&)$&%$+))*(*&()$)&%&$)%0&,&(&$,('%"
    b"0(-&+-)('($+&-(-%2$%'+$,%$&(,)*,&+-&%'&%&)'($)&%$&($+)*(&'&1$&,24$+)$,+&'('('(9&&%-%$%*1'&+*2&2%*(&&"
    b"'%,)&$.)'&)%*%&$%,-&+6+$%&$78*%&$/(&$,()$+$&+&'%$(&'($,+'),)&)(&&,)*%$(-&)&+0%,$%3('&%&&*&,%$,('('($"
    b"%&$(8')%&,$+'%$(*)(-%'(6%&$(-()&)0)%'1'%'/&('&+)'()'.&$($&(&&'&%*1'+,'%&-%,&$//&&))%$.$(&')%-,&%)/&&"
    b">'&%05%$%0))%&&')($)+,&'&),($>%$(2)'%'+*)&%&)&$%*)%*&/&&())-,&&+'%&-%3%*($&)+$%&)$('&%$(*&&),4'(&/&$"
    b"()$2(*))+&&$,%&2*%&&$&%&*&%'()&3('.$(&/'%2&$)+'&%&'+*&&%$()$+*%$%-,($(&)2',)($&&%))$%),/$(&'+'&)(*&)"
    b"&&%$/%&'&%$%&*%'(//)$&).2$&,(&&'%$&('(&'+&*&%/'($)&%5$.&'&('&)(*(&,)$)%0(*+,',))&+*/()'.&$(A&$%'+*(&"
    b"/&),/$2%$)&($%*&+$('.-&%3&,%$%$%'=*.$.-('($&%*%&-%&$))&)+$)('%&$1)'()$%*1'&%$%&$)@&*($&13%2'&%&))$%&"
    b"&*+'2%$('&%&0%)$(,)),$%)')(-%'+)'&+'()*&%')%-&7'+&5$&%&$.,$(&5*)%,'%*($('%$,+)*(*&&8(&&-(')%),$(*,(,"
    b"'&%*&(2*&&%)6%$%&')(&,&<&%&)'(3&.$(),$&%2'&&,($%)-('/($&.&$,()$2,)1$&%&*&)('%)0('&+$(,*&%&*+$&%)-%-%"
    b"&)$5%&$($.'&()),*/5%-/(&$1&,'%&'&%$)1,*+*,('&%&&'.)$(,&$,($)(,3&%&&'&&(-&)('(*&(*%$.,$($%-%$4$)&($(,"
    b"&*)).'&+&'%)&'%5&&-/&),($(0&+'&%/,'))(,)$/%),)*($%/)*(&$&%&0%&&$.',%,'%/$))%$=$,&%&)$&)('%$/($($)&,7"
    b"&-+$)&()$%&*)).&'%$+,)$&+&$&%)2'+$,(/$&/%$.$+$&)%,'%*%,/&$&($(6&(*&&/%$)+*+)$&(0%$)&%)')(,&*1$&($%*4"
    b"$&.$(*%$+'(&'('%&$+&&,2*&%2$(*%-('%',%*&%/&&,,$5&(*)%&$2&%$&1-%-)/+,)*&%)3)&('(&,$+*&.&)$,%'2)%)$(6."
    b"$%*&)/%$%*)($+&-%-.)$%$)./&&$&%&$())&$&+'&%,))*%)&'&,&()*&%'.&$1,$,(&*($(*&($.&'&+)'.$%*,)&/&($).,&-"
    b"&(*%$&).*)%&'.$()'7$&('%8-%3)(&))$('&%'%0,%'1&,&)$(&&*()*/&%-.$,%&)$+,*&&%&',%*2%,'($%')%),$)($+'%2$"
    b"&1$($,(*%0&,%-&%',%)0/%-.$,.$%)$&&&%&*%/)&,$)1*%&'.&),'%-&%&$,&%))'1&'($/)(/'(-)&))%*)/4,'(&,'%'+*&%"
    b"&/$&%&$+&&-/%$%*%,$&)%*%$,+&&$+-&&2%'&/+&&')2%,,'%0($.'(*&%,')1$&%)&/&'(-+'2&&%$(*&(3.,$%$%'.',)1$+)"
    b",*(,)&3(*&($($&.$%&'(&*&%)2/&&'&%$%&'&&.,'%$,&%$+,-(&&2$)1&&&$)(',,%',($1$(*%$2).0('&('+*&&(*&%$()$&"
    b"('%$(0.&$),%0%'(&*($,&(-&&%/$%'&+*+,$%)$($&)(&&-&%&6%&)*%)'())'%&*(&)$(,$,('($)%*1$+$,&(&'+*2(-&(/$1"
    b"$)+&'5%'%*)(')%&'%&*.'&%$(&-('&&.,$+&-%0%*.*%)&'%&&0($,,%$+$,%&'%&)$&&16%'+0%$()$('&()$($/%20&&,&&.$"
    b"(,0%,'&&)+&'+&'+$8@'%&$%'+&-%))&)$($&.$(&'&(*&&%,'('+*($($)&%-('='(&$('(&&'($.$%&*%$/)%0,%&*2&%&$.'%"
    b"&$.&'+&*%&,')&)/2+'4'.&*(,*%)'%5&&$($%-&&()&$7'&1&$),%/*&&(-(*+*+&'5%))&)<)&%&&'&($($,(*+'&%-%$(&*,("
    b"6(,$($)%$%*&('7&-%)'&4'.')($+8)'.'.'&4$&%*&+$.&'/.&$)%&*%'/%&&$.-&%*%&&'&(&'&+*&&.&/3&,&,('2,&+)&)$&"
    b"%)'&.'&%*(,-($&%$1,$(&&&*7/$%')%-%3,+&5'&%&*%&0&(*,(&&*(&&*&/%*.')('),(,'/('%/&,&$(2$($%$7$1'&&,&(*%"
    b",2,$)2&2%,)$%*&(&'&()$&)($,%-%&*&&.&&',,($($&%&),$('%,$&&&('(&,)')&%&*+$)%&6&&+-1-(&&*%0%*(,*1$%*+$1"
    b"&'&4'%,$+'&7',%2&)$2&(*7*($)('%'&&1$%)*+'2+,$(,&3%,&$)(,$&(*,1&'+$%-(',($('%&)&-%$&%-(0,($,&+*%0%*()"
    b"*&&%*($2,.$+$%'&&+$&)(')%*%&-()$&&%$($2+)-,%&$%'+*,.&$.&&,$(5'%&-%)&*%$1/'%&)2,3.'5&%)$)%&-(,,'&%/'("
    b"*&%')+$+&'+)*(2*%)')&($)1&))-($(*&&2%')%$(*%0,)(&'%)&/,'($)%))&$.$%$)+*($+,3%&-.'($(&$%*&/%'%&))'&()"
    b"'($()&))-1-(*('(&$%*&&)&)(*(*+'(0%$&%*%&)'&2,)&)+))$1&*(5$%&').,$2,.-,(6&%$/%&&$(&*('%/*+*.&-(*%))$+"
    b"'&&,%&*.&$8+$(&$%&'(-+2'('($2&&5('+&$)1$%&,)&'($%<%-%2'%&)$/%',&%&'($%$7,522'+*&)1$.$%)2)&$%*($,.),$"
    b"(,3&%$&(-)(&)-)&%$+$+&*%$+$&+&'%'.,')%'&/.&$)2&()&$.&$)&.').$(&,)$&),&%-.')/+*(2,$&%*($)()&$+)$&)($("
    b"&$))+-()'2(*%&'&%-,/%)'%$/&/($%&$&&&%/$()$&('&(,$&%-/()$)&/%5*+'.&'%$&.-+),$)+&&)&)$&)('+'&+')%&&-))"
    b"%&-%)$($&2.&$%6($%$.$+$&(-&/%)*)%6(2&$))%&2*%',5%&-%$)($&()&)'&&/%2-&5($)&%'&%)'&)%&*%-)%&,$%,$+)2&&"
    b"'7';&+,*)&,%-($&('2%)-&)&&4&&,&'()&'($%/&'.&$)&()&/&*)5%/$('(&*(3%'()0,%&-%-&+&$2)&($&()'%$&()0.'&%*"
    b"&&2%&*%$1$&.'%,,,$)&%-(&&*()$)24)'&%$($+)$(',/&%)*%'%*%&&-&%',=$%)'%6%0/+)&$))+$&&%)*+'),+&'(&*()$($"
    b"%/&8/'(&&&$)%*&&1&$())&-%&*%$)()/&'&&%/)-+*2,&%0)%&$&%$1'7$('%-&,($%9&,)&%&$.&*2(/$('+,$,.'(&&*%',%$"
    b",,,&%/,$+&&,-+-%*&%-,($&(/$(/&&/&)$1)*&&)&.))'5%)*%-()/$%&)$%$()0&+'%'('&4$)+/&$($,%'&+&$&&&%*%-&%-&"
    b").&$()$&%')%*)(*%)0(*%0&2%,,'&+'(*('(-.-+$,&%&&)$(0%',,&,&%&/&-40($1)'()$&.$)+$&&(*+-&%6&(&'+8$&%&&&"
    b"*+*%-($%',()5$(8'%-/+'.&'%$&.&&'1$(,*&%,'(*%)'()*%$))%&,2)6&)($,()'%'&%$/),%$%$@)'/($%&&)$%*&&+)$%3%"
    b"/&&'($.,)-&2%2&$%*&%*+$)($&))(&'.'))&+&,-.,$.$+$.*(-(3%'(&$.&)$&%$%*)/($)+$%&*&()$+*4)$&&&%-(0))%$%'"
    b"($%$.&&*%,)0&('+$%-(&8$(&'/)&%&)$1'),,&:'(&*%$&%&8'('($,%&))$%-())'%0,.'&+*+$,($&&(*%$2%$%'(&$)+&?($"
    b")(')&%*($%'&%-&).&3($()*&15&&$)%&&'.$,($&%-('%&*,&8.$%$1$%,&&&)$/(5&$)(0/,+&&*/)%'&)%'+-70%)$&%$(*($"
    b"%0)1$+0&($&(&'&&&()&-7-%$+)&)'%,$)(0)+$,/)%*.-(*)%,)'()&2*%/&2&&$&.3&%&&-+$(')($&('+5'&%$1$1)$(&*(&&"
    b"&'&%*,%&)$(,'27$,%&*,&%)&)&*(0&+$+2$($8&1*&($),)&())-&%$(&))*)4&$)(&'&%)6&(,$1$&)2+$('%$+,0%&',.&-%&"
    b")$&)%,&$.)'&+,2)/$($&&%&5*&.$@')&($7'&1$%*&&,('%*%'2%&'&&,%$%*),($%)$('(*(,)'&(*('.$&.)&')1$;)%,'(*("
    b"*%)2/&'&%'>%$()'()),$/%'.)-%)$)+$1$&/($1$%-%)&*%&*./-%*&&(2'(,$&&+$&&%$/%$/(&$($&.'%'&%,$,%'+0%&'.-+"
    b"'%&/&*)+$)%*($%),3(*/)7'4)*%,$1)-&($7,*)%5&$.&*(/8$+$4'&%$%*7')&/,%&$&%$%$/('&&(*&+,*,/%&&'%-(&)$)%*"
    b"&&&%*+5*&%*%&/'%-(*)4'(&&&*%*)&(,*()&$&&1$%/&$%'+&-%$($('C&')%*)($)&(,/&$('&+-%*&&)&%&$%'.&'%$+,*&.*"
    b"(*%&$%*()'+'('/7&)$&,%$%2$2%',))%$%*5+,$)(&),$,&&.,6&(,$('&+/*&%&*+/&)')(*:$+$.&$($($&%-(&2'&&%2'&&&"
    b".5$%'&&%*)(-%$%2&*+)2$%&'2('4,)'.-%*(-&%$(*%0&5),%'&%&$1&&/'(0&/%'/(-%$(*+$&&%&',1*&+*&%&&'%$%)$)&)1"
    b"$&)(*%9&($))2%)$&()$($(&'(&*+'&)($(')(,'%$%0&.&*(&$1&':&&,&&'&(,$&),(')2($($%&,$%-)%&'4&&/)'5+$&%$%&"
    b"-&/%$%,-&.':,$+-.$/.$+/-+$%'($(*%',%'%*($/+'&+-($&%2$+3&)(/'),+$)&%)&$1,$.&&&$&+*&2+$($%)$)(*&('1$5&"
    b"+*%-/&%'%,'%*%&$/+*%0+$(3&%&)&5')%$%'&%-)(/)$)(&)$&,%&&&'/&()2*(')&()$,&%'%/-%'()')+&*%'%,<&&%&'&(0("
    b"&$($(&6)%'(-&&&,($)+$))%0(&-,7)'()$,)($(0%&)'%2&$&+//,))'&%'('&%-(0%/&$)8,&%0&1&$('&&('($.$%-%&5*%-."
    b"&*&('%$%*,4'.*(/&$($&(0,(,/,$/7$%&$&(0&))&%5$()/$%'(&$%/$%5$.*/,8&($/+)$%$($('%5'%),&&*.$&/&(/-.&*51"
    b"&'&/&)1$,%$%-.'($,%'(*(&'&&)+)*(,$(//&)$.&-.$%)$&5&.&$1),$%*&%$($+$('&(,)&*%&,)0%&*&()$%$(/'(3('(&$,"
    b")12$,%&*&%'.'2,(0%$.'%'&%0%)-,&)(,$%&$)1&-&+'&&%&-)&%-&+&3(,$"
)
_stage2_cache[(3000, 100000)] = (
    3001, [2 * (c - 35) for c in _STAGE2_GAPS_3000_100000])


def _pm1_ratios(b1):
    """Checkpoint ratios whose product is lcm(1..b1).

    Checkpoints are 500, 1000, 2000 (truncated at b1); applying the
    ratios in sequence with a gcd check after each one reaches the
    full stage-1 exponent while letting solved batch members leave
    the modulus as early as possible.
    """
    ratios = _pm1_ratios_cache.get(b1)
    if ratios is None:
        primes = _primes_upto(b1)
        ratios = []
        prev = 1
        for bound in (500, 1000, 2000):
            if bound > b1:
                break
            exponent = 1
            for p in primes:
                if p > bound:
                    break
                q = p
                while q * p <= bound:
                    q *= p
                exponent *= q
            ratios.append(exponent // prev)
            prev = exponent
        ratios = tuple(ratios)
        _pm1_ratios_cache[b1] = ratios
    return ratios


def _stage2_data(b1, b2):
    key = (b1, b2)
    data = _stage2_cache.get(key)
    if data is None:
        primes = [p for p in _primes_upto(b2) if p > b1]
        gaps = [primes[i] - primes[i - 1] for i in range(1, len(primes))]
        data = (primes[0] if primes else None, gaps)
        _stage2_cache[key] = data
    return data


def _jacobi(a, n):
    """Jacobi symbol (a / n) for odd positive n."""
    a %= n
    result = 1
    while a:
        while not a & 1:
            a >>= 1
            if n & 7 in (3, 5):
                result = -result
        a, n = n, a
        if a & 3 == 3 and n & 3 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def _strong_lucas(n):
    """Strong Lucas probable-prime test, Selfridge parameters.

    D is the first of 5, -7, 9, -11, ... with Jacobi(D / n) = -1,
    P = 1, Q = (1 - D) / 4.  The caller guarantees n is odd, not a
    perfect square, has no prime factor <= 1000, and already passed
    strong Miller-Rabin base 2.  A V-only chain is used: with
    gcd(D, n) = 1, U_d == 0 iff 2*V_{d+1} == P*V_d (mod n), because
    D*U_d = 2*V_{d+1} - P*V_d.
    """
    if n % 5 in (2, 3):
        # Jacobi(5 / n) = (n / 5) = -1 by quadratic reciprocity.
        d_param, q_param = 5, -1
    else:
        d_param = -7
        while True:
            j = _jacobi(d_param, n)
            if j == -1:
                break
            if j == 0:
                return abs(d_param) == n
            d_param = -(d_param + 2) if d_param > 0 else -(d_param - 2)
            if d_param == 9:
                # Jacobi(9 / n) is 1 whenever it is defined; skip it.
                d_param = -11
        q_param = (1 - d_param) // 4
    # n + 1 = d * 2**s with d odd.
    d = n + 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if q_param == -1:
        # Q = -1: Q**k is just a sign, tracked by the parity of k.
        # Maintain (V_k, V_{k+1}) starting from k = 1: V_1 = P = 1,
        # V_2 = P**2 - 2Q = 3.
        vk, vk1 = 1, 3 % n
        k_odd = True
        for bit in bin(d)[3:]:
            if k_odd:
                v2k = (vk * vk + 2) % n
                v2k1 = (vk * vk1 + 1) % n
            else:
                v2k = (vk * vk - 2) % n
                v2k1 = (vk * vk1 - 1) % n
            if bit == "0":
                vk, vk1 = v2k, v2k1
                k_odd = False
            else:
                vk1 = (vk1 * vk1 - 2) % n if k_odd else (vk1 * vk1 + 2) % n
                vk = v2k1
                k_odd = True
        if vk == 0 or (2 * vk1 - vk) % n == 0:
            return True
        v = vk
        e_odd = k_odd
        for _ in range(s - 1):
            v = (v * v + 2) % n if e_odd else (v * v - 2) % n
            e_odd = False
            if v == 0:
                return True
        return False
    # General Q: maintain (V_k, V_{k+1}, Q**k) from k = 1.
    vk, vk1 = 1, (1 - 2 * q_param) % n
    qk = q_param % n
    for bit in bin(d)[3:]:
        v2k = (vk * vk - 2 * qk) % n
        v2k1 = (vk * vk1 - qk) % n
        if bit == "0":
            vk, vk1 = v2k, v2k1
            qk = qk * qk % n
        else:
            vk1 = (vk1 * vk1 - 2 * qk * q_param) % n
            vk = v2k1
            qk = qk * qk % n * q_param % n
    if vk == 0 or (2 * vk1 - vk) % n == 0:
        return True
    v, qe = vk, qk
    for _ in range(s - 1):
        v = (v * v - 2 * qe) % n
        qe = qe * qe % n
        if v == 0:
            return True
    return False


def _is_prime(n):
    """Exact primality for a piece with no prime factor <= 1000.

    The caller guarantees n > 10**6 and n is not a perfect square.
    Below 5.6e13 a proven Miller-Rabin base set runs; above it,
    Baillie-PSW (strong Miller-Rabin base 2 first, so composites
    almost always die before any Lucas work).
    """
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for limit, bases in _MR_TIERS:
        if n < limit:
            for a in bases:
                if a >= n:
                    a %= n
                    if a == 0:
                        continue
                x = pow(a, d, n)
                if x == 1 or x == n - 1:
                    continue
                for _ in range(s - 1):
                    x = x * x % n
                    if x == n - 1:
                        break
                else:
                    return False
            return True
    x = pow(2, d, n)
    if x != 1 and x != n - 1:
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return _strong_lucas(n)


def _fermat_factor(m):
    """Return a factor of m if its factors lie close together."""
    a = isqrt(m) + 1
    b2 = a * a - m
    for _ in range(_FERMAT_STEPS):
        b = isqrt(b2)
        if b * b == b2:
            return a - b
        b2 += 2 * a + 1
        a += 1
    return None


def _cube_factor(m):
    """Return the cube root of m if m is a perfect cube, else None."""
    r = round(m ** (1.0 / 3.0))
    for cand in (r - 1, r, r + 1):
        if cand > 1 and cand * cand * cand == m:
            return cand
    return None


def _balanced_groups(items, max_size):
    """Split items into groups of at most max_size, sizes balanced.

    Balancing avoids a degenerate last group of one (whose rho or
    stage-2 walk would run at single-modulus speed) when the count
    is one more than a multiple of max_size.
    """
    n = len(items)
    if n == 0:
        return []
    if n <= max_size:
        return [items]
    groups = (n + max_size - 1) // max_size
    base, extra = divmod(n, groups)
    out = []
    start = 0
    for i in range(groups):
        size = base + 1 if i < extra else base
        out.append(items[start:start + size])
        start += size
    return out


def _extract(found, remaining, g):
    """Move members of `remaining` split by gcd value g into `found`.

    Returns the members g does not split (including any member g
    covers entirely, whose two sides both collided at once).
    """
    still = []
    for m in remaining:
        d = gcd(g, m)
        if 1 < d < m:
            found[m] = d
        else:
            still.append(m)
    return still


def _pm1_group(numbers, b1, b2):
    """Pollard p-1 on one batch; return {m: proper factor} solved.

    Works modulo the product of the batch, so one pow() / one
    stage-2 step advances every member at once.  Members p-1 cannot
    split are absent from the result and fall through to rho.
    """
    found = {}
    remaining = list(numbers)
    modulus = prod(remaining)
    b = 2
    # Stage 1: checkpoint ratios up to b1.
    for ratio in _pm1_ratios(b1):
        b = pow(b, ratio, modulus)
        g = gcd(b - 1, modulus)
        if g > 1:
            remaining = _extract(found, remaining, g)
            if not remaining:
                return found
            modulus = prod(remaining)
            b %= modulus
        if b == 1:
            # 1 modulo every remaining member: further p-1 work with
            # this base can never split them.
            return found
    # Drop members the stage-1 base already covers entirely
    # (b == 1 mod m): p-1 can never split them, and leaving them in
    # the modulus would make every stage-2 block gcd divisible by
    # m, triggering a futile replay per block.
    alive = [m for m in remaining if b % m != 1]
    if not alive:
        return found
    if len(alive) != len(remaining):
        remaining = alive
        modulus = prod(remaining)
        b %= modulus
    # Stage 2: primes ell in (b1, b2]; check b**ell == 1 (mod p)
    # for a factor p of some member, batching the gcd every 64
    # primes.  Consecutive primes differ by a small even gap, so
    # b**ell updates by one multiply with a precomputed gap power.
    # No per-step values are stored: if both sides of a member
    # collide inside one block, the block is replayed from its
    # starting value.
    first_prime, gaps = _stage2_data(b1, b2)
    if first_prime is None:
        return found
    if not gaps:
        g = gcd(pow(b, first_prime, modulus) - 1, modulus)
        if g > 1:
            _extract(found, remaining, g)
        return found

    def gap_powers(base, mod):
        powers = {}
        step = base * base % mod
        current = 2
        value = step
        for gap in sorted(set(gaps)):
            while current < gap:
                value = value * step % mod
                current += 2
            powers[gap] = value
        return powers

    gap_pow = gap_powers(b, modulus)
    cur = pow(b, first_prime, modulus)
    # The first prime itself is checked with the first block.
    pending_first = cur - 1
    for start in range(0, len(gaps), 64):
        block = gaps[start:start + 64]
        block_start = cur
        q = pending_first
        pending_first = 1
        for gap in block:
            cur = cur * gap_pow[gap] % modulus
            q = q * (cur - 1) % modulus
        g = gcd(q, modulus)
        if g == 1:
            continue
        still = []
        for m in remaining:
            d = gcd(g, m)
            if 1 < d < m:
                found[m] = d
            elif d == m:
                # Both sides collided inside this block: replay it
                # prime by prime to isolate one side.
                replay = block_start
                candidates = [replay]
                for gap in block:
                    replay = replay * gap_pow[gap] % modulus
                    candidates.append(replay)
                hit = None
                for v in candidates:
                    dd = gcd(v - 1, m)
                    if 1 < dd < m:
                        hit = dd
                        break
                if hit is not None:
                    found[m] = hit
                else:
                    still.append(m)
            else:
                still.append(m)
        # Members with b == 1 (mod m) can never be split by stage 2
        # either; drop them to rho instead of replaying every
        # remaining block against them.
        remaining = [m for m in still if b % m != 1]
        if not remaining:
            return found
        modulus = prod(remaining)
        cur %= modulus
        b %= modulus
        # Gap powers were modulo the old modulus; the new modulus
        # divides it, so reduce instead of recomputing.
        gap_pow = {gap: value % modulus for gap, value in gap_pow.items()}
    return found


def _pollard_brent_single(n, c_start=1):
    """Return a nontrivial factor of composite n (single modulus)."""
    c = c_start
    y = 2
    while True:
        g = 1
        r = 1
        q = 1
        x = y
        ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = _RHO_BATCH if r - k > _RHO_BATCH else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += _RHO_BATCH
            r <<= 1
            if r > 1 << 24:  # pathological polynomial; retry below
                break
        if g == n:
            # Batch overshot: replay the last block one step at a time.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        c += 1
        y = 2 + c


def _rho_batch(numbers):
    """Return {m: proper factor} for a list of hard composites.

    Numbers are factored in balanced batches of up to six modulo the
    product of the batch, so each Python-level rho step advances up
    to six sequences at once.  A batch gcd extracts whichever
    factors have collided; solved members leave the modulus.  Any
    member the batch cannot isolate falls back to single-modulus
    rho, so the result is always a proper factor.
    """
    out = {}
    # Largest first: similar-sized numbers share a batch, so no
    # batch waits on one much harder member than the rest.
    numbers = sorted(numbers, reverse=True)
    for remaining in _balanced_groups(numbers, _GROUP):
        if len(remaining) == 1:
            m = remaining[0]
            out[m] = _pollard_brent_single(m)
            continue
        modulus = prod(remaining)
        y = 2
        r = 1
        q = 1
        while remaining:
            x = y
            for _ in range(r):
                y = (y * y + 1) % modulus
            k = 0
            while k < r and remaining:
                ys = y
                lim = _RHO_BATCH if r - k > _RHO_BATCH else r - k
                for _ in range(lim):
                    y = (y * y + 1) % modulus
                    q = q * (x - y) % modulus
                g = gcd(q, modulus)
                k += _RHO_BATCH
                if g == 1:
                    continue
                still = []
                for m in remaining:
                    d = gcd(g, m)
                    if 1 < d < m:
                        out[m] = d
                    elif d == m:
                        # Both factors collided inside the accumulated
                        # product: replay the last block modulo m
                        # alone to isolate one of them.
                        yy = ys % m
                        xx = x % m
                        dd = 1
                        for _ in range(lim):
                            yy = (yy * yy + 1) % m
                            dd = gcd(xx - yy, m)
                            if dd != 1:
                                break
                        if 1 < dd < m:
                            out[m] = dd
                        else:
                            out[m] = _pollard_brent_single(m, c_start=2)
                    else:
                        still.append(m)
                remaining = still
                if remaining:
                    modulus = prod(remaining)
                    y %= modulus
                    x %= modulus
                    q = 1
            r <<= 1
            if r > 1 << 21 and remaining:
                # Far beyond the expected collision time for factors
                # below 2**31; finish the stragglers individually.
                for m in remaining:
                    out[m] = _pollard_brent_single(m, c_start=2)
                remaining = []
    return out


def _split_hard(items):
    """Split every hard composite item into two proper-factor pieces.

    Items are (index, m) pairs; the same m may appear for several
    indices and is split only once.
    """
    owners = {}
    for idx, m in items:
        owners.setdefault(m, []).append(idx)
    pieces = []

    def emit(m, d):
        for idx in owners[m]:
            pieces.append((idx, d))
            pieces.append((idx, m // d))

    remaining = []
    for m in owners:
        d = _cube_factor(m)
        if d is None:
            d = _fermat_factor(m)
        if d is not None and 1 < d < m:
            emit(m, d)
        else:
            remaining.append(m)
    # Pollard p-1 in balanced batches, bounds scaled per batch.
    remaining.sort(reverse=True)
    after_pm1 = []
    for group in _balanced_groups(remaining, _GROUP):
        bits = group[0].bit_length()
        bounds = None
        for min_bits, b1, b2 in _PM1_BOUNDS:
            if bits >= min_bits:
                bounds = (b1, b2)
                break
        if bounds is None:
            after_pm1.extend(group)
            continue
        found = _pm1_group(group, bounds[0], bounds[1])
        for m, d in found.items():
            emit(m, d)
        after_pm1.extend(m for m in group if m not in found)
    # Brent rho for whatever p-1 left.
    if after_pm1:
        for m, d in _rho_batch(after_pm1).items():
            emit(m, d)
    return pieces


def factor_all(values):
    """Return a list of sorted prime-factor lists, one per input value."""
    uniq = list(dict.fromkeys(values))
    results = [[] for _ in uniq]
    pieces = []
    for idx, n in enumerate(uniq):
        m = n
        g = gcd(m, _PRIMORIAL)
        if g > 1:
            for p in _SMALL_PRIMES:
                if g == 1:
                    break
                if p * p > g:
                    # g itself is prime.
                    while m % g == 0:
                        results[idx].append(g)
                        m //= g
                    g = 1
                    break
                if g % p == 0:
                    while m % p == 0:
                        results[idx].append(p)
                        m //= p
                    while g % p == 0:
                        g //= p
        if m > 1:
            pieces.append((idx, m))
    while pieces:
        # Classify each piece exactly once: prime, perfect square
        # (recurse on the root), or hard composite to split.  Every
        # piece is coprime to the primorial, so a piece <= 10**6
        # has no prime factor <= 1000 and must be prime.
        hard = []
        next_pieces = []
        for idx, m in pieces:
            if m <= 1000000:
                results[idx].append(m)
                continue
            root = isqrt(m)
            if root * root == m:
                next_pieces.append((idx, root))
                next_pieces.append((idx, root))
            elif _is_prime(m):
                results[idx].append(m)
            else:
                hard.append((idx, m))
        if hard:
            next_pieces.extend(_split_hard(hard))
        pieces = next_pieces
    for factors in results:
        factors.sort()
    by_value = dict(zip(uniq, results))
    return [by_value[v] for v in values]


def solve_text(text):
    nums = list(map(int, text.split()))
    if not nums:
        return ""
    count = nums[0]
    values = nums[1:1 + count]
    if len(values) < count:  # tolerate a missing/short count line
        values = nums[1:] if len(nums) > 1 else nums
    lines = [" ".join(map(str, facs)) for facs in factor_all(values)]
    return "\n".join(lines) + ("\n" if lines else "")


def main():
    names = []
    if os.path.isdir("/input"):
        names = sorted(name for name in os.listdir("/input")
                       if name.endswith(".in"))
    if names:
        os.makedirs("/output", exist_ok=True)
        for name in names:
            with open(os.path.join("/input", name), "r") as fh:
                result = solve_text(fh.read())
            out_name = name[:-3] + ".out"
            with open(os.path.join("/output", out_name), "w") as fh:
                fh.write(result)
    else:
        sys.stdout.write(solve_text(sys.stdin.read()))


if __name__ == "__main__":
    main()
