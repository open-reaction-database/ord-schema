# Copyright 2026 Open Reaction Database Project Authors
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#      http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
"""Tests for ord_schema.scripts.enumerate_submessages."""

import pandas as pd
import pytest

from ord_schema import message_helpers, validations
from ord_schema.proto import reaction_pb2
from ord_schema.scripts import enumerate_submessages


@pytest.fixture
def reaction_filename(tmp_path) -> str:
    reaction = reaction_pb2.Reaction()
    component = reaction.inputs["substrate"].components.add()
    component.identifiers.add(type="SMILES", value="CCO")
    component.is_limiting = True
    component.amount.mass.value = 1
    component.amount.mass.units = reaction_pb2.Mass.GRAM
    reaction.outcomes.add().conversion.value = 75
    reaction.provenance.record_created.time.value = "2023-07-01"
    reaction.provenance.record_created.person.name = "test"
    reaction.provenance.record_created.person.email = "test@example.com"
    filename = (tmp_path / "reaction.pbtxt").as_posix()
    message_helpers.save_message(reaction, filename)
    return filename


def _run(reaction_filename, tmp_path, template, spreadsheet, *flags):
    template_filename = tmp_path / "template.pbtxt"
    template_filename.write_text(template)
    spreadsheet_filename = tmp_path / "spreadsheet.csv"
    spreadsheet.to_csv(spreadsheet_filename, index=False)
    output_filename = (tmp_path / "output.pbtxt").as_posix()
    argv = [
        "--reaction",
        reaction_filename,
        "--template",
        template_filename.as_posix(),
        "--spreadsheet",
        spreadsheet_filename.as_posix(),
        "--output",
        output_filename,
        *flags,
    ]
    enumerate_submessages.main(enumerate_submessages.parse_args(argv))
    return message_helpers.load_message(output_filename, reaction_pb2.Reaction)


def test_main(reaction_filename, tmp_path):
    template = """
    reaction_time: $time$
    analyses { key: "lc" value { type: LC } }
    products {
      identifiers { type: SMILES value: "CC=O" }
      measurements { analysis_key: "lc" type: YIELD percentage { value: $yield$ } }
    }
    """
    spreadsheet = pd.DataFrame({"time": ["5 min", "1 h"], "yield": [12.5, 61.0]})
    reaction = _run(
        reaction_filename, tmp_path, template, spreadsheet, "--field", "outcomes"
    )
    validations.validate_message(reaction, raise_on_error=True)
    original = message_helpers.load_message(reaction_filename, reaction_pb2.Reaction)
    assert reaction.outcomes[0] == original.outcomes[0]
    assert [outcome.reaction_time for outcome in reaction.outcomes[1:]] == [
        reaction_pb2.Time(value=5, units=reaction_pb2.Time.MINUTE),
        reaction_pb2.Time(value=1, units=reaction_pb2.Time.HOUR),
    ]
    assert [
        outcome.products[0].measurements[0].percentage.value
        for outcome in reaction.outcomes[1:]
    ] == [12.5, 61.0]


def test_main_nested_field(reaction_filename, tmp_path):
    template = "type: PRESSURE_TRANSDUCER time: $time$ pressure: $pressure$"
    spreadsheet = pd.DataFrame(
        {"time": ["0 s", "30 s"], "pressure": ["1 atm", "2 bar"]}
    )
    reaction = _run(
        reaction_filename,
        tmp_path,
        template,
        spreadsheet,
        "--field",
        "conditions.pressure.measurements",
    )
    assert [
        measurement.pressure
        for measurement in reaction.conditions.pressure.measurements
    ] == [
        reaction_pb2.Pressure(value=1, units=reaction_pb2.Pressure.ATMOSPHERE),
        reaction_pb2.Pressure(value=2, units=reaction_pb2.Pressure.BAR),
    ]


def test_main_no_validate(reaction_filename, tmp_path):
    template = "reaction_time { value: $minutes$ units: MINUTE }"
    spreadsheet = pd.DataFrame({"minutes": [-5]})
    with pytest.raises(ValueError, match="Reaction with templated outcomes is not"):
        _run(reaction_filename, tmp_path, template, spreadsheet, "--field", "outcomes")
    reaction = _run(
        reaction_filename,
        tmp_path,
        template,
        spreadsheet,
        "--field",
        "outcomes",
        "--no-validate",
    )
    assert reaction.outcomes[1].reaction_time.value == -5
