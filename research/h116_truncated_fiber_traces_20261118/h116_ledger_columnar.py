#!/usr/bin/env python3
"""Pack and unpack the H116 TSV evidence ledger without information loss."""

from __future__ import annotations

import argparse
import struct
from pathlib import Path


MAGIC = b"H116BIN1"
SIGNED_COLUMNS = {6, 17}
STRING_COLUMNS = {0, 12}
DERIVED_COLUMNS = {3, 15, 16, 17, 18, 19, 21}


def read_tsv(path: Path) -> tuple[list[str], list[list[str]]]:
    data = path.read_bytes()
    if b"\r" in data or not data.endswith(b"\n"):
        raise ValueError("ledger must be LF-terminated without CR bytes")
    lines = data.decode("ascii").splitlines()
    if len(lines) < 3:
        raise ValueError("ledger must contain two headers and at least one row")
    rows = [line.split("\t") for line in lines[2:]]
    columns = len(rows[0])
    if columns != 25 or any(len(row) != columns for row in rows):
        raise ValueError("ledger rows must have exactly 25 fields")
    return lines[:2], rows


def ordered_values(rows: list[list[str]], column: int) -> list[str]:
    values: list[str] = []
    seen: set[str] = set()
    for row in rows:
        if row[column] not in seen:
            seen.add(row[column])
            values.append(row[column])
    if len(values) > 256:
        raise ValueError(f"too many strings in column {column}")
    return values


def encode_varint(value: int) -> bytes:
    if value < 0:
        raise ValueError("unsigned varint cannot encode a negative value")
    output = bytearray()
    while value >= 0x80:
        output.append((value & 0x7F) | 0x80)
        value >>= 7
    output.append(value)
    return bytes(output)


def decode_varint(data: bytes, cursor: int) -> tuple[int, int]:
    value = 0
    shift = 0
    while cursor < len(data) and shift <= 63:
        byte = data[cursor]
        cursor += 1
        value |= (byte & 0x7F) << shift
        if byte < 0x80:
            return value, cursor
        shift += 7
    raise ValueError("invalid or truncated varint")


def zigzag_encode(value: int) -> int:
    return 2 * value if value >= 0 else -2 * value - 1


def zigzag_decode(value: int) -> int:
    return value // 2 if value % 2 == 0 else -(value // 2) - 1


def derived_field(fields: list[str], column: int) -> str:
    if column == 3:
        prime_component = fields[0].split("-")[1]
        if not prime_component.startswith("fp"):
            raise ValueError("slug does not encode a base prime")
        return str(int(prime_component[2:]))
    p = int(fields[3])
    if column == 15:
        return str((int(fields[14]) * int(fields[4])) % p)
    if column == 16:
        d = int(fields[14])
        return str((d * d * int(fields[5])) % p)
    if column == 17:
        return str(-int(fields[6]))
    if column == 18:
        return str(2 * (p + 1) - int(fields[7]))
    if column == 19:
        return fields[8]
    if column == 21:
        return fields[20]
    raise ValueError(f"column {column} is not derived")


def put_string(output: bytearray, value: str) -> None:
    encoded = value.encode("ascii")
    if len(encoded) > 65535:
        raise ValueError("string is too long for codec")
    output.extend(struct.pack("<H", len(encoded)))
    output.extend(encoded)


def get_string(data: bytes, cursor: int) -> tuple[str, int]:
    if cursor + 2 > len(data):
        raise ValueError("truncated string length")
    length = struct.unpack_from("<H", data, cursor)[0]
    cursor += 2
    end = cursor + length
    if end > len(data):
        raise ValueError("truncated string")
    return data[cursor:end].decode("ascii"), end


def pack(source: Path, destination: Path) -> None:
    headers, rows = read_tsv(source)
    tables = {column: ordered_values(rows, column) for column in STRING_COLUMNS}
    indexes = {column: {value: index for index, value in enumerate(values)} for column, values in tables.items()}
    output = bytearray(MAGIC)
    output.extend(struct.pack("<IB", len(rows), len(rows[0])))
    for header in headers:
        put_string(output, header)
    for column in sorted(STRING_COLUMNS):
        values = tables[column]
        output.extend(struct.pack("<BB", column, len(values) - 1))
        for value in values:
            put_string(output, value)
    for row in rows:
        for column, value in enumerate(row):
            if column in DERIVED_COLUMNS:
                if value != derived_field(row, column):
                    raise ValueError(f"derived column {column} is inconsistent")
            elif column in STRING_COLUMNS:
                output.append(indexes[column][value])
            else:
                integer = int(value)
                output.extend(
                    encode_varint(zigzag_encode(integer) if column in SIGNED_COLUMNS else integer)
                )
    destination.write_bytes(bytes(output))


def unpack(source: Path, destination: Path) -> None:
    data = source.read_bytes()
    if not data.startswith(MAGIC) or len(data) < len(MAGIC) + 5:
        raise ValueError("unexpected binary ledger schema")
    cursor = len(MAGIC)
    rows, columns = struct.unpack_from("<IB", data, cursor)
    cursor += 5
    if rows <= 0 or columns != 25:
        raise ValueError("invalid binary ledger dimensions")
    headers: list[str] = []
    for _ in range(2):
        value, cursor = get_string(data, cursor)
        headers.append(value)
    tables: dict[int, list[str]] = {}
    for expected_column in sorted(STRING_COLUMNS):
        if cursor + 2 > len(data):
            raise ValueError("truncated string table")
        column, maximum_index = struct.unpack_from("<BB", data, cursor)
        cursor += 2
        if column != expected_column:
            raise ValueError("unexpected string-table column")
        values: list[str] = []
        for _ in range(maximum_index + 1):
            value, cursor = get_string(data, cursor)
            values.append(value)
        tables[column] = values
    decoded_rows: list[str] = []
    for _ in range(rows):
        fields: list[str] = []
        for column in range(columns):
            if column in DERIVED_COLUMNS:
                fields.append(derived_field(fields, column))
            elif column in STRING_COLUMNS:
                if cursor >= len(data):
                    raise ValueError("truncated string-table index")
                index = data[cursor]
                cursor += 1
                if index >= len(tables[column]):
                    raise ValueError("invalid string-table index")
                fields.append(tables[column][index])
            else:
                integer, cursor = decode_varint(data, cursor)
                fields.append(str(zigzag_decode(integer) if column in SIGNED_COLUMNS else integer))
        decoded_rows.append("\t".join(fields))
    if cursor != len(data):
        raise ValueError("trailing binary ledger data")
    destination.write_text("\n".join(headers + decoded_rows) + "\n", encoding="ascii", newline="\n")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("pack", "unpack"))
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    arguments = parser.parse_args()
    if arguments.mode == "pack":
        pack(arguments.source, arguments.destination)
    else:
        unpack(arguments.source, arguments.destination)


if __name__ == "__main__":
    main()
