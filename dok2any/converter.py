import os
import argparse
from typing import Optional
import re
from openbabel import openbabel

def dok2xyz(dok_content: str) -> Optional[str]:
    """Convert a single DOK structure block to XYZ string.

    DOK blocks are expected to contain lines starting with REMARK (optional)
    and atom coordinate lines (ATOM/HETATM). XYZ header uses the first REMARK line.

    Returns None when no atom lines are present.
    """
    remarks = []
    atom_lines = []

    for raw in dok_content.splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith('REMARK Cluster'):
            remarks.append(line)
        elif line.startswith('ATOM') or line.startswith('HETATM'):
            atom_lines.append(line)

    if not atom_lines:
        return None

    comment = 'REMARK from dok file => ' + remarks[0] if remarks else ''

    # Build XYZ content
    xyz_lines = [str(len(atom_lines)), comment]

    for atom_line in atom_lines:
        parts = atom_line.split()
        # Be defensive about the field positions; fall back if short
        if len(parts) < 8:
            # Skip malformed atom lines
            continue
        atom_token = parts[2]
        # Extract element letters (strip digits and other symbols)
        m = re.match(r"([A-Za-z]+)", atom_token)
        element = m.group(1) if m else atom_token
        # Normalize element capitalization: first letter upper, rest lower
        element = (element[:1].upper() + element[1:].lower()) if element else 'C'

        x, y, z = parts[5], parts[6], parts[7]
        xyz_lines.append(f"{element} {x} {y} {z}")

    # If every atom line was malformed (unlikely), bail out
    if len(xyz_lines) <= 2:
        return None

    return "\n".join(xyz_lines) + "\n"

def xyz_converter(input_xyz_content: str, output_format: str) -> str:
    """Convert an XYZ string to the requested output format using Open Babel.

    Raises ValueError/RuntimeError on failure.
    """
    # Create an Open Babel conversion object
    obConversion = openbabel.OBConversion()
    if not obConversion.SetInAndOutFormats("xyz", output_format):
        raise ValueError(f"Unsupported output format: {output_format}")

    # Create a molecule object
    mol = openbabel.OBMol()

    # Read the .xyz content
    if not obConversion.ReadString(mol, input_xyz_content):
        raise ValueError("Failed to parse XYZ content")

    # Convert the molecule to the desired output format
    output_content = obConversion.WriteString(mol) or ""
    if not output_content.strip():
        raise RuntimeError("Open Babel conversion produced empty output")

    return output_content

def process_dok_file(dok_file_path: str, output_format: str, output_file_path: str) -> int:
    """Process a single .dok file and write all structures to one output file.

    Returns the number of structures converted.
    """
    # Ensure output directory exists (works for both file and folder workflows)
    out_dir = os.path.dirname(output_file_path) or "."
    os.makedirs(out_dir, exist_ok=True)

    converted = 0
    current_block: list[str] = []

    with open(dok_file_path, 'r') as infile, open(output_file_path, 'w') as outfile:
        for raw in infile:
            line = raw.strip()
            if not line:
                continue
            if line.startswith('ATOM') or line.startswith('HETATM') or line.startswith('REMARK Cluster'):
                current_block.append(line)
            elif line.startswith('END'):
                if current_block:
                    dok_content = '\n'.join(current_block)
                    xyz_content = dok2xyz(dok_content)
                    if xyz_content:
                        try:
                            output_content = xyz_converter(xyz_content, output_format)
                        except Exception as exc:
                            print(f"Warning: skipping a structure due to conversion error: {exc}")
                        else:
                            outfile.write(output_content)
                            outfile.write("\n")
                            converted += 1
                    current_block = []

        # Handle trailing block without END
        if current_block:
            dok_content = '\n'.join(current_block)
            xyz_content = dok2xyz(dok_content)
            if xyz_content:
                try:
                    output_content = xyz_converter(xyz_content, output_format)
                except Exception as exc:
                    print(f"Warning: skipping trailing structure due to conversion error: {exc}")
                else:
                    outfile.write(output_content)
                    outfile.write("\n")
                    converted += 1

    print(f"Converted {converted} structure(s) from {dok_file_path} -> {output_file_path}")
    return converted

def process_dok_folder(input_folder: str, output_format: str, output_dir: str) -> int:
    """Process all .dok files in a folder.

    Returns the total number of structures converted across files.
    """
    os.makedirs(output_dir, exist_ok=True)

    total = 0
    for filename in os.listdir(input_folder):
        if filename.lower().endswith('.dok'):
            dok_file_path = os.path.join(input_folder, filename)
            output_file_path = os.path.join(output_dir, filename[:-4] + f'.{output_format}')
            total += process_dok_file(dok_file_path, output_format, output_file_path)
    return total

def main() -> None:
    parser = argparse.ArgumentParser(description='Convert DOK files to specified output format using Open Babel.')
    parser.add_argument('-idok', metavar='input_dok', type=str, required=True,
                        help='Path to the folder containing DOK files or a single DOK file')
    parser.add_argument('-oformat', metavar='output_format', type=str, required=True,
                        help='Output format for conversion (e.g., mol2, pdb, sdf)')
    parser.add_argument('-odir', metavar='output_dir', type=str, required=True,
                        help='Path to the output directory')

    args = parser.parse_args()

    input_dok = args.idok
    output_format = args.oformat.lower()  # Ensure the output format is lowercase
    output_dir = args.odir

    # Ensure output directory exists for both single-file and folder modes
    os.makedirs(output_dir, exist_ok=True)

    if os.path.isdir(input_dok):
        total = process_dok_folder(input_dok, output_format, output_dir)
        print(f"Total structures converted: {total}")
    elif os.path.isfile(input_dok) and input_dok.lower().endswith('.dok'):
        output_file_path = os.path.join(output_dir, os.path.basename(input_dok)[:-4] + f'.{output_format}')
        count = process_dok_file(input_dok, output_format, output_file_path)
        print(f"Total structures converted: {count}")
    else:
        print(f"Error: {input_dok} is neither a directory nor a valid DOK file.")

if __name__ == "__main__":
    main()
