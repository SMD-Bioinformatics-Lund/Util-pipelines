"""CSV parsing shared by the SV depth benchmark and OLWGS model selection."""

import csv


def read_csv(path, required=()):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream, skipinitialspace=True, strict=True)
        reader.fieldnames = [name.strip() for name in reader.fieldnames or []]
        if not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError(f"{path} needs a nonempty header with unique columns")
        for field in required:
            if field not in reader.fieldnames:
                raise ValueError(f"{path} needs a {field} column")
        rows = []
        for row in reader:
            if None in row:
                raise ValueError(f"{path}:{reader.line_num} has extra fields")
            rows.append({k: (v or "").strip() for k, v in row.items()})
        return rows
