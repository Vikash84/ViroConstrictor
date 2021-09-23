import sys
from .functions import files

from .parser import valid_args


def main():
    flags = valid_args(sys.argv[1:])
