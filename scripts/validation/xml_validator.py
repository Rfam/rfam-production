import os
import sys
import argparse
import subprocess

# EBI Search schema (http://www.ebi.ac.uk/ebisearch/XML4dbDumps.xsd), kept next to this script so
# validation does not depend on that URL being up. Set EBI_SEARCH_XSD to use another copy or the URL.
SCHEMA = os.environ.get("EBI_SEARCH_XSD",
                        os.path.join(os.path.dirname(os.path.abspath(__file__)), "XML4dbDumps.xsd"))

# ---------------------------------------------------------------------------------------------


def validate_xml_dump(xml_file):
    """
    Validates Rfam XML dumps using xmllint

    xml_file: An XML dump used to index Rfam release data

    return: True upon success, False for failure
    """
    # Popen/communicate rather than subprocess.run so this runs under Python 2 and 3
    process = subprocess.Popen(["xmllint", "--schema", SCHEMA, "--noout", xml_file],
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    error = process.communicate()[1]
    if process.returncode != 0:
        # xmllint's output is bytes under Python 3 and str under Python 2
        getattr(sys.stderr, "buffer", sys.stderr).write(error)
        return False

    return True


# ---------------------------------------------------------------------------------------------


def parse_arguments():
    """
    Simple argument parsing using python's argparse

    return: Python's argparse parser object
    """

    parser = argparse.ArgumentParser()

    parser.add_argument("--input", help="Single XML file or directory", action="store")
    parser.add_argument("--log", help="Generate a log file listing all XML files failining validation",
                        action="store_true")

    return parser

# ---------------------------------------------------------------------------------------------


if __name__ == '__main__':

    parser_obj = parse_arguments()
    args = parser_obj.parse_args()

    if os.path.isfile(args.input):
        if validate_xml_dump(args.input) is False:
            print (args.input)

    elif os.path.isdir(args.input):
        fp = None

        if args.log:
            fp = open(os.path.join(args.input, "error.log"), 'w')

        xml_files = [x for x in os.listdir(args.input) if x.endswith(".xml")]
        for xml_file in xml_files:
            if validate_xml_dump(os.path.join(args.input, xml_file)) is False:
                if args.log:
                    fp.write(xml_file + '\n')
                else:
                    print (xml_file)

        if args.log:
            fp.close()
