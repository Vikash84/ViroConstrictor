import argparse
import os
import sys
import multiprocessing

from .functions import MyHelpFormatter, files
from .version import __version__

def get_args(given_args=None, parser=None):
    
    
    if given_args == None or parser == None:
        raise TypeError(
            "get_args() requires both a parser and a list of arguments to parse"
        )

    def dir_path(argument):
        if os.path.isdir(argument):
            return argument
        raise argparse.ArgumentTypeError(f"Error: {argument} is not a directory")

    def currentpath():
        return os.getcwd()

    def CheckIfFasta(argument):
        if argument.lower().endswith(".fa") or argument.lower().endswith(".fasta"):
            return argument
        raise argparse.ArgumentTypeError(f"{argument} is not a FASTA file")

    main_args = parser.add_argument_group("Main arguments")

    main_args.add_argument(
        "--input",
        "-i",
        type=dir_path,
        metavar="DIR",
        help="The directory containing the input fastq(.gz) files",
        required=True,
    )

    main_args.add_argument(
        "--output",
        "-o",
        type=str,
        default=currentpath(),
        metavar="DIR",
        help="The output directory with results",
        required=True,
    )

    main_args.add_argument(
        "--primers",
        "-pr",
        type=CheckIfFasta,
        metavar="FASTA",
        help="The file containing the primer sequences which were used, in FASTA format",
        required=True,
    )

    main_args.add_argument(
        "--platform",
        "-pf",
        default="nanopore",
        const="nanopore",
        nargs="?",
        choices=("nanopore", "illumina", "iontorrent"),
        help="The sequencing platform used for the input data, either being 'nanopore', 'illumina', or 'iontorrent', see the docs for more info",
        required=True,
    )

    main_args.add_argument(
        "--amplicon-type",
        "-at",
        default="end-to-end",
        const="end-to-end",
        nargs="?",
        choices=("end-to-end", "end-to-mid"),
        help="The amplicon type used for the input data, either being 'end-to-end' or 'end-to-mid', see the docs for more info",
        required=True,
    )

    target_args = parser.add_argument_group("Viral target arguments")

    target_args.add_argument(
        "--viral-target",
        "--virus",
        "-vir",
        type=str,
        metavar="STR",
        help="The name of the viral target, e.g. 'Measles' (or abbreviated: Mev). Input is case-insensitive. Please see the docs for more info",
        required=True,
    )

    target_args.add_argument(
        "--type",
        "-vt",
        type=str,
        metavar="STR",
        help="An extra clarification of the chosen viral target. e.g. to start an analysis of Measles, type A. Use '?' if you don't know the type. Please see the docs for more info",
        required=False,
    )

    target_args.add_argument(
        "--subtype",
        "-st",
        type=str,
        metavar="STR",
        help="The subtype of chosen viral target. e.g. Measles, type D, subtype 8. Use '?' if you don't know the subtype. Please see the docs for more info",
        required=False,
    )

    worker_args = parser.add_argument_group("Workflow arguments")

    worker_args.add_argument(
        "--dryrun",
        action="store_true",
        help="Run the workflow without executing the commands, often used for debugging",
    )

    worker_args.add_argument(
        "--notemp",
        action="store_true",
        help="Ensure that temporary files are kept in place, whereas they are usually deleted. Useful for debugging",
    )

    worker_args.add_argument(
        "--quiet",
        action="store_true",
        help="Suppress all output or rule information except for errors",
    )

    additionals = parser.add_argument_group("Helper arguments")

    additionals.add_argument(
        "--threads",
        "-t",
        default=min(multiprocessing.cpu_count(), 128),
        metavar="N",
        type=int,
        help=f"Number of local threads that are available to use.\nDefault is the number of available threads in your system ({min(multiprocessing.cpu_count(), 128)})",
    )

    additionals.add_argument(
        "--help",
        "-h",
        action="help",
        default=argparse.SUPPRESS,
        help="show this help message and exit",
    )

    additionals.add_argument(
        "--version",
        "-v",
        action="version",
        version=f"{parser.prog} {__version__}",
        help="show %(prog)s's version number and exit",
    )

    flags = parser.parse_args(given_args)

    return flags


def GetRefSets():
    """
    This function returns a nested dict of all the reference sequences that are available
    """
    refs = {}
    for x in os.listdir(files.ref_seq):
        refs[x] = {}

    for x in refs:
        for y in os.listdir(os.path.join(files.ref_seq, x)):
            refs[x][os.path.splitext(y)[0].split("_")[0]] = []

    for x in refs:
        for y in refs.get(x):
            for z in os.listdir(os.path.join(files.ref_seq, x)):
                if y in os.path.splitext(z)[0].split("_")[0]:
                    refs[x][y].append(os.path.splitext(z)[0].split("_")[1])
    return refs

def valid_args(given_args=None):
    parser = argparse.ArgumentParser(
        prog="ViroConstrictor",
        usage="%(prog)s [required options] [optional arguments]",
        description="ViroConstrictor: a pipeline for analysing Viral targeted (amplicon) sequencing data in order to generate a biologically valid consensus sequence.",
        formatter_class=MyHelpFormatter,
        add_help=False,
    )

    if len(given_args) < 1:
        print(
            f"{parser.prog} was called but no arguments were given, please try again\n\tUse '{parser.prog} -h' to see the help document"
        )
        sys.exit(1)
    else:
        parsed_flags = get_args(given_args, parser)

    print(parsed_flags)
    
    refs = GetRefSets()
    
    #supported_refs = [item.lower() for sublist in [k.split('_') for k in refs.keys()] for item in sublist]
    #print(supported_refs)
    
    if any(x in parsed_flags.viral_target.lower() for x in [item.lower() for sublist in [k.split('_') for k in refs.keys()] for item in sublist]):
        print("Found a match")
    
    return parsed_flags
