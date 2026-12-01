# Third-party notices

## libzpaq

`third_party/libzpaq/libzpaq.cpp` and `libzpaq.h` are from Matt Mahoney's ZPAQ
7.15 distribution. [Source archive](https://mattmahoney.net/dc/zpaq715.zip) ·
[Upstream documentation](https://mattmahoney.net/dc/zpaq.html)
The implementation identifies itself as version 7.15; the upstream header's
comment identifies version 7.12, as shipped in that distribution.

The source includes its own notices. Matt Mahoney releases his portions to the
public domain with an unrestricted-use fallback grant. Embedded libdivsufsort
2.00 is copyright 2003-2008 Yuta Mori under the MIT license; its full permission
and warranty text is retained inside `libzpaq.cpp`. Embedded AES and Salsa20/8
code is described by upstream as public domain. Those notices remain intact.

## liblzma

MZPAQ links against liblzma from XZ Utils. The Windows build uses the static
library supplied with Rtools45. The upstream API and licensing information
are at <https://tukaani.org/xz/liblzma-api/index.html>.

## MZPAQ source

The project's source has not yet been assigned a distribution license by its
owner.
