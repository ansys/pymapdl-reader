# Copyright (C) 2021 - 2026 Synopsys, Inc. and ANSYS, Inc. All rights reserved.
# SPDX-License-Identifier: MIT
#
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.

"""Regression tests using synthetic element stress records."""

import struct

import numpy as np
import pytest

from ansys.mapdl.reader import _binary_reader


def _record(values, dtype, compressed=False):
    """Encode a MAPDL record with a header size measured in 4-byte words."""
    values = np.asarray(values, dtype=dtype)
    payload = values.tobytes()
    flags = 0x80000000 if values.dtype.kind == "i" else 0
    if values.dtype == np.dtype("<f4"):
        flags |= 0x40000000
    if compressed:
        # One window containing all values; the decoder returns a scalar count.
        flags |= 0x10000000
        payload = struct.pack("<4i", values.size, 1, 0, values.size) + payload
    words = len(payload) // 4
    return struct.pack("<II", words, flags) + payload + struct.pack("<I", words)


def _element_records(path, missing, source_columns, precision, compressed):
    """Write three element tables and ENS records with distinct nodal data."""
    blob = bytearray(16)  # Zero is reserved for a missing element pointer.
    locations = []
    expected = []
    for index, node_count in enumerate((8, 4, 8)):
        values = np.arange(node_count * source_columns, dtype=precision).reshape(
            node_count, source_columns
        ) + 1000 * (index + 1)
        expected.append(values)
        if index in missing:
            locations.append(0)
            continue
        pointers = np.zeros(25, dtype="<i4")
        pointers[2] = (8 + pointers.nbytes + 4) // 4  # ENS record, in words.
        locations.append(len(blob) // 4)
        blob.extend(_record(pointers, "<i4"))
        blob.extend(_record(values, precision, compressed))
    path.write_bytes(blob)
    return np.asarray(locations, dtype=np.int64), expected


@pytest.mark.parametrize("missing", [(), (0,), (1,), (0, 1)])
@pytest.mark.parametrize("source_columns", [6, 11, 15])
@pytest.mark.parametrize("target_columns", [6, 11])
@pytest.mark.parametrize("precision", ["<f4", "<f8"])
@pytest.mark.parametrize("compressed", [False, True])
def test_element_stress_record_alignment(
    tmp_path, missing, source_columns, target_columns, precision, compressed
):
    """Missing records and varying component counts must preserve node rows."""
    path = tmp_path / "element-records.bin"
    locations, expected = _element_records(
        path, missing, source_columns, precision, compressed
    )
    node_counts = (8, 4, 8)
    total_nodes = sum(node_counts)
    sentinel = 987654321.0
    # Extra rows catch writes beyond the selected element domain safely, even
    # with the old flat-copy implementation and a 15-component source record.
    output = np.full((total_nodes + 32, target_columns), np.nan, dtype=np.float64)
    output[total_nodes:] = sentinel
    _binary_reader.read_element_stress(
        str(path),
        locations,
        np.array([0, *node_counts], dtype=np.int64),
        np.array([1, 2, 3], dtype=np.int32),
        output,
        target_columns,
        np.array([185, 187, 186], dtype=np.int32),
        0,
        0,
    )
    offset = 0
    for index, node_count in enumerate(node_counts):
        block = output[offset : offset + node_count]
        offset += node_count
        if index in missing:
            assert np.isnan(block).all()
        else:
            width = min(source_columns, target_columns)
            np.testing.assert_array_equal(block[:, :width], expected[index][:, :width])
            assert np.isnan(block[:, width:]).all()
    np.testing.assert_array_equal(output[total_nodes:], sentinel)


@pytest.mark.parametrize("per_node_angles", [False, True])
@pytest.mark.parametrize("precision", ["<f4", "<f8"])
@pytest.mark.parametrize("compressed", [False, True])
def test_element_stress_rotation_after_strided_copy(
    tmp_path, per_node_angles, precision, compressed
):
    """Rotate all stress rows without changing padding or trailing guards."""
    path = tmp_path / "rotated-element.bin"
    node_count = 8
    values = np.tile(np.arange(1, 7, dtype=precision), (node_count, 1))
    values[:, :3] += np.arange(node_count)[:, None] * 10
    angles = np.tile([90, 0, 0], (node_count if per_node_angles else 1, 1))
    pointers = np.zeros(25, dtype="<i4")
    pointers[2] = (8 + pointers.nbytes + 4) // 4
    stress_record = _record(values, precision, compressed)
    pointers[9] = pointers[2] + len(stress_record) // 4
    path.write_bytes(
        bytes(16)
        + _record(pointers, "<i4")
        + stress_record
        + _record(angles, precision, compressed)
    )
    output = np.full((node_count + 32, 11), np.nan, dtype=np.float64)
    output[node_count:] = 987654321.0
    _binary_reader.read_element_stress(
        str(path),
        np.array([4], dtype=np.int64),
        np.array([0, node_count], dtype=np.int64),
        np.array([1], dtype=np.int32),
        output,
        11,
        np.array([185], dtype=np.int32),
        0,
        1,
    )
    expected = values[:, [1, 0, 2, 3, 5, 4]].copy()
    expected[:, [3, 5]] *= -1
    np.testing.assert_allclose(output[:node_count, :6], expected, atol=1e-12)
    assert np.isnan(output[:node_count, 6:]).all()
    np.testing.assert_array_equal(output[node_count:], 987654321.0)
