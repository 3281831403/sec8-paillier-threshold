"""Public contract tests for threshold Paillier decryption."""

from __future__ import annotations

import pytest

from paithr import (
    add_ciphertexts,
    add_partial,
    begin_decryption,
    combine_decryption,
    encrypt,
    keygen,
    seal_decryption,
    split_key,
    verify_share,
)

SEED = bytes(range(32))
MODULUS = 391886836571393012305336147114123128637009377947169334875452960124777252751990695244865920971023559219963495698382973428139444555785597814131080799410273
GENERATOR = 23172844372575578910265483448641698604960728668597733181546594839548177165122
HELPER = 302240128781996483527728886106575813583233187877233407349186844483542911052106804752807242473637431761796269734777358772629554195562291915830092323380116
SHARE_ONE = 97971709142848253076334036778530782159252344486792333718863240031194313187979379370601359297748939863535612952086501642061609575647031682995305453191023
NONCE = bytes(range(16))


def _setup():
    key = keygen(SEED, 2, 3)
    split = split_key(key)
    return key, split


def test_public_keygen_shape() -> None:
    key = keygen(SEED, 2, 3)
    public = key["public"]
    assert public["n"] == MODULUS
    assert public["g"] == GENERATOR
    assert public["mu"] == HELPER
    assert public["threshold"] == 2
    assert public["count"] == 3
    with pytest.raises(ValueError):
        keygen(SEED, 1, 3)
    with pytest.raises(ValueError):
        keygen(SEED, 4, 3)
    with pytest.raises(ValueError):
        keygen(SEED, 2, 9)


def test_public_share_split() -> None:
    key, split = _setup()
    assert split["shares"][0] == {"index": 1, "value": SHARE_ONE}
    assert len(split["shares"]) == 3
    assert len(split["commitments"]) == 2
    for share in split["shares"]:
        assert verify_share(key["public"], split["commitments"], share) is True
    tampered = dict(split["shares"][0], value=split["shares"][0]["value"] + 1)
    assert verify_share(key["public"], split["commitments"], tampered) is False


def test_public_two_of_three_decryption() -> None:
    key, split = _setup()
    ciphertext = encrypt(key["public"], 42, NONCE)
    for subset in ((0, 1), (0, 2), (1, 2)):
        state = begin_decryption(key["public"], ciphertext)
        for position in subset:
            state = add_partial(state, split["shares"][position], split["commitments"])
        state = seal_decryption(state)
        assert combine_decryption(state) == 42


def test_public_homomorphic_addition() -> None:
    key, split = _setup()
    public = key["public"]
    combined = add_ciphertexts(
        public,
        encrypt(public, 7, NONCE),
        encrypt(public, 5, NONCE),
    )
    state = begin_decryption(public, combined)
    state = add_partial(state, split["shares"][0], split["commitments"])
    state = add_partial(state, split["shares"][2], split["commitments"])
    assert combine_decryption(seal_decryption(state)) == 12
    with pytest.raises(ValueError):
        add_ciphertexts(public, combined, 0)


def test_public_phase_ordering() -> None:
    key, split = _setup()
    public = key["public"]
    ciphertext = encrypt(public, 5, NONCE)
    state = begin_decryption(public, ciphertext)
    with pytest.raises(ValueError):
        combine_decryption(state)
    state = add_partial(state, split["shares"][0], split["commitments"])
    with pytest.raises(ValueError):
        seal_decryption(state)
    with pytest.raises(ValueError):
        add_partial(state, split["shares"][0], split["commitments"])
    sealed = seal_decryption(add_partial(state, split["shares"][1], split["commitments"]))
    with pytest.raises(ValueError):
        add_partial(sealed, split["shares"][2], split["commitments"])
    assert combine_decryption(sealed) == 5