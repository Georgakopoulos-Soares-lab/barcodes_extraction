"""barcodesdb -- find DNA barcodes absent from a sequence database.

The heavy lifting (k-mer scanning, bitmap scanning, index decoding) is done by
compiled C++ programs; this package provides the command line interface and
input planning around them.
"""

__version__ = "1.0.0"
__all__ = ["__version__"]
