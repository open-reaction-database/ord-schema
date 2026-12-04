# Copyright 2020 Open Reaction Database Project Authors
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
"""Tests for ord_schema.units."""

import http.client
import logging
import os
import ssl
import urllib.error
from unittest import mock

import pytest
from rdkit import Chem

from ord_schema import message_helpers, resolvers
from ord_schema.proto import reaction_pb2

# The live resolver smoke tests below run on a single CI matrix entry (set by the
# workflow) to avoid tripping PubChem's per-IP throttling; locally they always run.
# A PubChem 503 falls through to CIR/OPSIN rather than failing, but if every
# resolver is unreachable we skip rather than fail so a third-party outage never
# reddens the build.
_live_resolvers = pytest.mark.skipif(
    os.environ.get("ORD_LIVE_RESOLVERS", "true") != "true",
    reason="live resolver smoke tests run on a single CI matrix entry",
)


def _skip_if_resolver_unavailable(caplog):
    """Skip the calling test when a resolver signalled an upstream outage.

    A 5xx from any resolver (PubChem 503 PUGREST.ServerBusy, CIR 500) means the service
    is rate-limiting or down, not that resolution logic is broken; resolvers log it at
    INFO. A wrong-but-resolved answer still fails via the test's own assertions.
    """
    if "ServerBusy" in caplog.text or "HTTP Error 5" in caplog.text:
        pytest.skip("resolver unavailable (5xx); skipping live resolver smoke test")


class TestNameResolvers:
    @_live_resolvers
    def test_resolve_names(self, caplog):
        def roundtrip_smi(smi):
            return Chem.MolToSmiles(Chem.MolFromSmiles(smi))

        message = reaction_pb2.Reaction()
        message.inputs["test"].components.add().identifiers.add(
            type="NAME", value="aspirin"
        )
        with caplog.at_level(logging.INFO, logger="ord_schema.resolvers"):
            modified = resolvers.resolve_names(message)
        _skip_if_resolver_unavailable(caplog)
        assert modified
        resolved_smi = roundtrip_smi(
            message.inputs["test"].components[0].identifiers[1].value
        )
        assert resolved_smi == roundtrip_smi("CC(=O)Oc1ccccc1C(O)=O")
        assert (
            message.inputs["test"].components[0].identifiers[1].type
            == reaction_pb2.CompoundIdentifier.CompoundIdentifierType.SMILES
        )
        assert (
            "NAME resolved"
            in message.inputs["test"].components[0].identifiers[1].details
        )

    def test_resolve_names_mocked(self, monkeypatch):
        # Hermetic counterpart to test_resolve_names: covers the resolve_names
        # plumbing (adds a SMILES identifier with details) without the live call,
        # so the logic stays covered if the live smoke test is ever removed.
        monkeypatch.setattr(
            "ord_schema.resolvers.resolve_name",
            mock.MagicMock(return_value=("CC(=O)Oc1ccccc1C(=O)O", "PubChem API")),
        )
        message = reaction_pb2.Reaction()
        message.inputs["test"].components.add().identifiers.add(
            type="NAME", value="aspirin"
        )
        assert resolvers.resolve_names(message)
        identifier = message.inputs["test"].components[0].identifiers[1]
        assert identifier.type == reaction_pb2.CompoundIdentifier.SMILES
        assert identifier.value == "CC(=O)Oc1ccccc1C(=O)O"
        assert identifier.details == "NAME resolved by the PubChem API"


class TestInputResolvers:
    @_live_resolvers
    def test_input_resolve(self, caplog):
        def roundtrip_smi(smi):
            return Chem.MolToSmiles(Chem.MolFromSmiles(smi))

        string = "10 g of THF"
        with caplog.at_level(logging.INFO, logger="ord_schema.resolvers"):
            reaction_input = resolvers.resolve_input(string)
        _skip_if_resolver_unavailable(caplog)
        assert len(reaction_input.components) == 1
        assert reaction_input.components[0].amount.mass == reaction_pb2.Mass(
            value=10, units="GRAM"
        )
        assert reaction_input.components[0].identifiers[
            0
        ] == reaction_pb2.CompoundIdentifier(type="NAME", value="THF")
        assert (
            reaction_input.components[0].identifiers[1].type
            == reaction_pb2.CompoundIdentifier.SMILES
        )
        assert roundtrip_smi(
            reaction_input.components[0].identifiers[1].value
        ) == roundtrip_smi("C1COCC1")

        string = "100 mL of 5.0uM sodium hydroxide in water"
        with caplog.at_level(logging.INFO, logger="ord_schema.resolvers"):
            reaction_input = resolvers.resolve_input(string)
        _skip_if_resolver_unavailable(caplog)
        assert len(reaction_input.components) == 2
        assert reaction_input.components[0].amount.moles == reaction_pb2.Moles(
            value=500, units="NANOMOLE"
        )
        assert reaction_input.components[0].identifiers[
            0
        ] == reaction_pb2.CompoundIdentifier(type="NAME", value="sodium hydroxide")
        assert (
            reaction_input.components[0].identifiers[1].type
            == reaction_pb2.CompoundIdentifier.SMILES
        )
        assert roundtrip_smi(
            reaction_input.components[0].identifiers[1].value
        ) == roundtrip_smi("[Na+].[OH-]")
        assert reaction_input.components[1].amount.volume == reaction_pb2.Volume(
            value=100, units="MILLILITER"
        )
        assert reaction_input.components[1].amount.volume_includes_solutes
        assert reaction_input.components[1].identifiers[
            0
        ] == reaction_pb2.CompoundIdentifier(type="NAME", value="water")
        assert (
            reaction_input.components[1].identifiers[1].type
            == reaction_pb2.CompoundIdentifier.SMILES
        )
        assert roundtrip_smi(
            reaction_input.components[1].identifiers[1].value
        ) == roundtrip_smi("O")

    def test_input_resolve_mocked(self, monkeypatch):
        # Hermetic counterpart to test_input_resolve: exercises the real string
        # parsing and amount handling while mocking name resolution, so the logic
        # stays covered if the live smoke test is ever removed.
        smiles_by_name = {
            "THF": "C1COCC1",
            "sodium hydroxide": "[Na+].[OH-]",
            "water": "O",
        }
        monkeypatch.setattr(
            "ord_schema.resolvers.resolve_name",
            lambda _value_type, value: (smiles_by_name[value], "PubChem API"),
        )

        reaction_input = resolvers.resolve_input("10 g of THF")
        assert len(reaction_input.components) == 1
        assert reaction_input.components[0].amount.mass == reaction_pb2.Mass(
            value=10, units="GRAM"
        )
        assert reaction_input.components[0].identifiers[
            0
        ] == reaction_pb2.CompoundIdentifier(type="NAME", value="THF")
        assert (
            reaction_input.components[0].identifiers[1].type
            == reaction_pb2.CompoundIdentifier.SMILES
        )
        assert reaction_input.components[0].identifiers[1].value == "C1COCC1"

        reaction_input = resolvers.resolve_input(
            "100 mL of 5.0uM sodium hydroxide in water"
        )
        assert len(reaction_input.components) == 2
        assert reaction_input.components[0].amount.moles == reaction_pb2.Moles(
            value=500, units="NANOMOLE"
        )
        assert reaction_input.components[0].identifiers[
            0
        ] == reaction_pb2.CompoundIdentifier(type="NAME", value="sodium hydroxide")
        assert reaction_input.components[0].identifiers[1].value == "[Na+].[OH-]"
        assert reaction_input.components[1].amount.volume == reaction_pb2.Volume(
            value=100, units="MILLILITER"
        )
        assert reaction_input.components[1].amount.volume_includes_solutes
        assert reaction_input.components[1].identifiers[
            0
        ] == reaction_pb2.CompoundIdentifier(type="NAME", value="water")
        assert reaction_input.components[1].identifiers[1].value == "O"

    @pytest.mark.parametrize(
        ("string", "expected"),
        [
            (
                "100 g of 5.0uM sodium hydroxide in water",
                "amount of solution must be a volume",
            ),
            ("100 L of 5 grapes in water", "String does not match template"),
        ],
    )
    def test_input_resolve_should_fail(self, string, expected):
        with pytest.raises((KeyError, ValueError), match=expected):
            resolvers.resolve_input(string)


def _http_error(code: int, msg: str) -> urllib.error.HTTPError:
    # urllib's HTTPError stub declares hdrs/fp as non-Optional, but the runtime
    # accepts None for both — fine for tests where we never read them.
    return urllib.error.HTTPError("", code, msg, hdrs=None, fp=None)  # ty: ignore[invalid-argument-type]


def _mock_urlopen(
    monkeypatch, body: bytes, *, remaining: int | None = 0
) -> mock.MagicMock:
    """Patches urlopen with a response whose read returns ``body``.

    Args:
        monkeypatch: The pytest fixture.
        body: The response body.
        remaining: Bytes the response still owes, as urllib reports through ``length``.
            0 is a complete body, a positive value a truncated one, and None a chunked
            response, which declares no length at all.

    Returns:
        The patched urlopen mock; its ``return_value`` is the response.
    """
    response = mock.MagicMock()
    response.read.return_value = body
    response.length = remaining
    response.__enter__.return_value = response
    urlopen = mock.MagicMock(return_value=response)
    monkeypatch.setattr("ord_schema.resolvers.urllib.request.urlopen", urlopen)
    return urlopen


class TestPubChemResolve:
    def test_pubchem_resolve(self, monkeypatch):
        urlopen = _mock_urlopen(monkeypatch, b"CC(=O)Oc1ccccc1C(=O)O\n")
        assert resolvers._pubchem_resolve("name", "aspirin") == "CC(=O)Oc1ccccc1C(=O)O"
        assert urlopen.call_count == 1

    def test_requests_the_smiles_property(self, monkeypatch):
        # IsomericSMILES survives only as an alias for SMILES.
        urlopen = _mock_urlopen(monkeypatch, b"CC(=O)Oc1ccccc1C(=O)O\n")
        resolvers._pubchem_resolve("name", "aspirin")
        assert urlopen.call_args.args[0] == (
            "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/aspirin/"
            "property/SMILES/txt"
        )

    def test_several_matches_are_declined(self, monkeypatch):
        # A name matching several CIDs comes back one SMILES per line, and RDKit parses
        # only the first, so passing the body on would keep an arbitrary candidate.
        _mock_urlopen(
            monkeypatch,
            b"CCC(C)C(C(=O)NC(C(C)C)C(=O)O)N\n"
            b"CC[C@H](C)[C@@H](C(=O)N[C@@H]([C@@H](C)CC)C(=O)O)N\n",
        )
        with pytest.raises(resolvers._ResolverError, match="2 compounds match"):
            resolvers._pubchem_resolve("name", "II")

    def test_blank_lines_do_not_count_as_matches(self, monkeypatch):
        _mock_urlopen(monkeypatch, b"\nCC(=O)Oc1ccccc1C(=O)O\n\n")
        assert resolvers._pubchem_resolve("name", "aspirin") == "CC(=O)Oc1ccccc1C(=O)O"

    def test_several_matches_fall_through(self, monkeypatch):
        _mock_urlopen(monkeypatch, b"CCO\nOCCO\n")
        found = mock.MagicMock(return_value="OCCO")
        monkeypatch.setattr(
            "ord_schema.resolvers._NAME_RESOLVERS",
            {"PubChem API": resolvers._pubchem_resolve, "found": found},
        )
        assert resolvers.resolve_name("name", "II") == ("OCCO", "found")

    def test_does_not_retry_503(self, monkeypatch):
        # A 503 is raised on the first attempt without retrying; resolve_name then
        # falls through to the next resolver (see TestNameResolveFallback).
        urlopen = mock.MagicMock(side_effect=_http_error(503, "PUGREST.ServerBusy"))
        monkeypatch.setattr("ord_schema.resolvers.urllib.request.urlopen", urlopen)
        with pytest.raises(resolvers._ResolverError):
            resolvers._pubchem_resolve("name", "aspirin")
        assert urlopen.call_count == 1


class TestCanonicalizeSmiles:
    def test_canonicalizes(self):
        # OCCO and C(CO)O are the same molecule written two ways; both must
        # produce the canonical form "OCCO".
        assert resolvers.canonicalize_smiles("OCCO") == "OCCO"
        assert resolvers.canonicalize_smiles("C(CO)O") == "OCCO"

    def test_invalid_smiles_raises(self):
        with pytest.raises(ValueError, match="Could not parse SMILES"):
            resolvers.canonicalize_smiles("not a smiles")

    def test_keeps_enhanced_stereochemistry(self):
        # Consumers parse the result rather than string-matching it, so the stereo
        # group is worth keeping: a plain SMILES would assert one configuration.
        assert resolvers.canonicalize_smiles("C[C@H](N)O |o1:1|") == "C[C@H](N)O |o1:1|"

    def test_agrees_with_the_shared_helper(self):
        mol = Chem.MolFromSmiles("C(CO)O")
        assert resolvers.canonicalize_smiles(
            "C(CO)O"
        ) == message_helpers.canonical_smiles(mol)


class TestOpsinResolve:
    def test_opsin_resolve(self, monkeypatch):
        urlopen = _mock_urlopen(monkeypatch, b"OCCO\n")
        # value_type is ignored by OPSIN.
        assert resolvers._opsin_resolve("name", "ethane-1,2-diol") == "OCCO"
        assert urlopen.call_count == 1

    @pytest.mark.parametrize(
        ("name", "body"),
        [
            ("methyl", b"[CH3]\n"),
            ("bromo", b"[Br]\n"),
            ("Boc", b"[C](=O)OC(C)(C)C\n"),
        ],
    )
    def test_substituent_radicals_are_declined(self, monkeypatch, name, body):
        # The EBI service parses substituent prefixes as radicals, and RDKit reads them
        # without complaint, so a fragment would be written as the compound.
        _mock_urlopen(monkeypatch, body)
        with pytest.raises(resolvers._ResolverError, match="radical"):
            resolvers._opsin_resolve("name", name)

    @pytest.mark.parametrize(
        ("name", "body", "expected"),
        [
            ("sodium chloride", b"[Na+].[Cl-]\n", "[Na+].[Cl-]"),
            ("azanium", b"[NH4+]\n", "[NH4+]"),
        ],
    )
    def test_bracket_atoms_without_radicals_resolve(
        self, monkeypatch, name, body, expected
    ):
        # Brackets alone do not mark a radical; only unpaired electrons do.
        _mock_urlopen(monkeypatch, body)
        assert resolvers._opsin_resolve("name", name) == expected

    def test_a_radical_is_not_written_to_the_compound(self, monkeypatch):
        _mock_urlopen(monkeypatch, b"[CH3]\n")
        monkeypatch.setattr(
            "ord_schema.resolvers._NAME_RESOLVERS",
            {"OPSIN": resolvers._opsin_resolve},
        )
        message = reaction_pb2.Reaction()
        message.inputs["test"].components.add().identifiers.add(
            type="NAME", value="methyl"
        )
        assert not resolvers.resolve_names(message)
        assert len(message.inputs["test"].components[0].identifiers) == 1


class TestCactusResolve:
    def test_cactus_resolve(self, monkeypatch):
        urlopen = _mock_urlopen(monkeypatch, b"OCCO\n")
        # value_type is ignored by CIR.
        assert resolvers._cactus_resolve("name", "ethylene glycol") == "OCCO"
        assert urlopen.call_count == 1

    def test_cactus_resolve_takes_first_line(self, monkeypatch):
        # CIR can return multiple newline-separated representations.
        _mock_urlopen(monkeypatch, b"OCCO\nC(CO)O\n")
        assert resolvers._cactus_resolve("name", "ethylene glycol") == "OCCO"

    @_live_resolvers
    def test_cactus_resolve_live(self):
        try:
            smiles = resolvers._cactus_resolve("name", "aspirin")
        except resolvers._ResolverError as error:
            pytest.skip(f"CIR unavailable ({error}); skipping live resolver smoke test")
        assert Chem.MolToSmiles(Chem.MolFromSmiles(smiles)) == Chem.MolToSmiles(
            Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(O)=O")
        )


class TestNameResolveFallback:
    def test_falls_back_to_next_resolver(self, monkeypatch):
        # A resolver that cannot answer must not strand the chain.
        first = mock.MagicMock(side_effect=resolvers._ResolverError("down"))
        second = mock.MagicMock(return_value="OCCO")
        monkeypatch.setattr(
            "ord_schema.resolvers._NAME_RESOLVERS", {"first": first, "second": second}
        )
        assert resolvers.resolve_name("name", "ethylene glycol") == ("OCCO", "second")
        first.assert_called_once_with("name", "ethylene glycol")
        second.assert_called_once_with("name", "ethylene glycol")

    def test_raises_when_no_resolver_succeeds(self, monkeypatch):
        only = mock.MagicMock(side_effect=resolvers._ResolverError("down"))
        monkeypatch.setattr("ord_schema.resolvers._NAME_RESOLVERS", {"only": only})
        with pytest.raises(ValueError, match="Could not resolve"):
            resolvers.resolve_name("name", "definitely-not-a-compound")


class TestFailuresReachTheFallbackChain:
    @pytest.mark.parametrize(
        "error",
        [
            _http_error(404, "Not Found"),
            _http_error(503, "PUGREST.ServerBusy"),
            TimeoutError("timed out"),
            urllib.error.URLError("name resolution failed"),
            ConnectionResetError("connection reset by peer"),
            ssl.SSLError("handshake failure"),
            http.client.IncompleteRead(b"OCC"),
        ],
    )
    def test_every_failure_becomes_a_resolver_error(self, monkeypatch, error):
        # resolve_name catches one type, so every way a request can fail has to arrive
        # as that type; anything escaping ends the chain instead of falling through to
        # the next resolver. Catching OSError is what makes this hold -- URLError,
        # TimeoutError, the connection errors and SSLError are all subclasses of it.
        monkeypatch.setattr(
            "ord_schema.resolvers.urllib.request.urlopen",
            mock.MagicMock(side_effect=error),
        )
        with pytest.raises(resolvers._ResolverError):
            resolvers._opsin_resolve("name", "ethanol")


class TestResponseHandling:
    def test_an_oversized_response_is_rejected(self, monkeypatch):
        # A resolver answers with one SMILES, so a body past the cap means the upstream
        # is misbehaving and is not worth buffering.
        monkeypatch.setattr("ord_schema.resolvers._MAX_RESPONSE_BYTES", 8)
        _mock_urlopen(monkeypatch, b"C" * 9)
        with pytest.raises(resolvers._ResolverError, match="too much data"):
            resolvers._opsin_resolve("name", "ethanol")

    def test_a_body_that_ends_early_is_rejected(self, monkeypatch):
        # read(size) stops at EOF without raising, so a connection dropped mid-body
        # would otherwise hand back a short answer as the resolved structure -- and a
        # truncated SMILES usually parses, as a different molecule.
        _mock_urlopen(monkeypatch, b"OCC", remaining=9)
        with pytest.raises(resolvers._ResolverError, match="ended early"):
            resolvers._opsin_resolve("name", "ethanol")

    def test_a_chunked_body_declares_no_length(self, monkeypatch):
        # PubChem and CIR answer chunked, where length is None and an early end raises
        # IncompleteRead instead, so the check must not fire on a healthy response.
        _mock_urlopen(monkeypatch, b"OCCO\n", remaining=None)
        assert resolvers._opsin_resolve("name", "ethane-1,2-diol") == "OCCO"

    def test_an_undecodable_body_does_not_end_the_chain(self, monkeypatch):
        # An error page in some other encoding would otherwise raise UnicodeDecodeError
        # past the translation and abort resolution. It cannot parse as a structure
        # either way, so it degrades to a normal failed lookup.
        _mock_urlopen(monkeypatch, b"\xff\xfe caf\xe9")
        assert resolvers._opsin_resolve("name", "ethanol")  # Does not raise.

    @pytest.mark.parametrize(
        "resolve",
        [
            resolvers._pubchem_resolve,
            resolvers._cactus_resolve,
            resolvers._opsin_resolve,
        ],
    )
    def test_every_resolver_bounds_its_request(self, monkeypatch, resolve):
        # Without a timeout, an upstream that accepts the connection and then goes
        # quiet blocks the calling thread indefinitely.
        urlopen = _mock_urlopen(monkeypatch, b"OCCO\n")
        resolve("name", "ethylene glycol")
        assert urlopen.call_args.kwargs["timeout"] == resolvers._TIMEOUT_SECONDS

    @pytest.mark.parametrize(
        "resolve",
        [
            resolvers._pubchem_resolve,
            resolvers._cactus_resolve,
            resolvers._opsin_resolve,
        ],
    )
    def test_a_name_cannot_rewrite_the_request_path(self, monkeypatch, resolve):
        # quote() leaves "/" alone by default, so an unescaped name could climb the
        # path and resolve a different compound than the one asked for.
        urlopen = _mock_urlopen(monkeypatch, b"OCCO\n")
        resolve("name", "../../../pug/compound/cid/2244")
        assert "/../" not in urlopen.call_args.args[0]


class TestBlankResponses:
    def test_a_blank_body_is_not_a_resolution(self, monkeypatch):
        # "" would be written out as a SMILES identifier holding nothing, which also
        # counts as structural -- so the compound would be skipped by any later pass.
        blank = mock.MagicMock(return_value="")
        found = mock.MagicMock(return_value="OCCO")
        monkeypatch.setattr(
            "ord_schema.resolvers._NAME_RESOLVERS", {"blank": blank, "found": found}
        )
        assert resolvers.resolve_name("name", "ethylene glycol") == ("OCCO", "found")

    def test_a_message_is_unmodified_when_every_resolver_is_blank(self, monkeypatch):
        monkeypatch.setattr(
            "ord_schema.resolvers._NAME_RESOLVERS",
            {"blank": mock.MagicMock(return_value="")},
        )
        message = reaction_pb2.Reaction()
        message.inputs["test"].components.add().identifiers.add(
            type="NAME", value="aspirin"
        )
        assert not resolvers.resolve_names(message)
        assert len(message.inputs["test"].components[0].identifiers) == 1


class TestResolveNamesSkipsStructuralIdentifiers:
    def test_skips_compound_with_existing_smiles(self, monkeypatch):
        # If a Compound already has a structural identifier, name resolution
        # must not be attempted.
        called = mock.MagicMock()
        monkeypatch.setattr("ord_schema.resolvers.resolve_name", called)
        message = reaction_pb2.Reaction()
        compound = message.inputs["test"].components.add()
        compound.identifiers.add(type="NAME", value="aspirin")
        compound.identifiers.add(type="SMILES", value="CC(=O)Oc1ccccc1C(=O)O")
        assert not resolvers.resolve_names(message)
        called.assert_not_called()

    def test_swallows_value_error(self, monkeypatch):
        # When resolve_name raises ValueError, resolve_names skips that NAME and
        # reports no modification.
        monkeypatch.setattr(
            "ord_schema.resolvers.resolve_name",
            mock.MagicMock(side_effect=ValueError("not found")),
        )
        message = reaction_pb2.Reaction()
        message.inputs["test"].components.add().identifiers.add(
            type="NAME", value="zzzzzz"
        )
        assert not resolvers.resolve_names(message)


class TestResolveInputBadFormat:
    def test_missing_of_separator(self):
        with pytest.raises(ValueError, match="does not match template"):
            resolvers.resolve_input("just a description")


class TestResolverRejectsUnusableAnswers:
    def test_falls_through_to_the_next_resolver(self, monkeypatch, caplog):
        # A junk answer stored as a SMILES identifier counts as structural, which would
        # mask the compound from every later pass; the next resolver has to get a turn.
        monkeypatch.setattr(
            resolvers,
            "_NAME_RESOLVERS",
            {
                "broken": lambda _t, _v: "not a smiles",
                "working": lambda _t, _v: "CC(=O)Oc1ccccc1C(=O)O",
            },
        )
        with caplog.at_level(logging.INFO, logger="ord_schema.resolvers"):
            smiles, resolver = resolvers.resolve_name("name", "aspirin")
        assert (smiles, resolver) == ("CC(=O)Oc1ccccc1C(=O)O", "working")
        assert "no usable structure" in caplog.text

    def test_raises_when_every_answer_is_unusable(self, monkeypatch):
        monkeypatch.setattr(
            resolvers,
            "_NAME_RESOLVERS",
            {"broken": lambda _t, _v: "not a smiles", "empty": lambda _t, _v: ""},
        )
        with pytest.raises(ValueError, match="Could not resolve"):
            resolvers.resolve_name("name", "aspirin")

    def test_a_bad_answer_does_not_block_a_later_pass(self, monkeypatch):
        # The end-to-end consequence: nothing structural is recorded, so resolve_names
        # still has work to do the next time it runs.
        monkeypatch.setattr(
            resolvers, "_NAME_RESOLVERS", {"broken": lambda _t, _v: "not a smiles"}
        )
        message = reaction_pb2.Reaction()
        message.inputs["x"].components.add().identifiers.add(
            type="NAME", value="aspirin"
        )
        assert not resolvers.resolve_names(message)
        monkeypatch.setattr(
            resolvers,
            "_NAME_RESOLVERS",
            {"working": lambda _t, _v: "CC(=O)Oc1ccccc1C(=O)O"},
        )
        assert resolvers.resolve_names(message)
