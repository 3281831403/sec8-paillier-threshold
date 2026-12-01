"""Threshold Paillier decryption with Shamir shares over the integers.

The modulus is a product of two 96 bit primes, the generator is a seeded
element of ``Z(n^2)*`` and the secret exponent is the Carmichael value of the
modulus.  The dealer evaluates an integer coefficient polynomial at the share
indexes, so Lagrange reconstruction at zero is exact over the integers.  Each
server publishes ``c^(2 * delta * s_i)``; combining with the integer Lagrange
coefficients scaled by ``delta = count!`` recovers ``c^(2 * delta^2 * lambda)``.
"""

from __future__ import annotations

import hashlib
import math

_KEY_BITS = 96
_MAX_MESSAGE = 999
_MAX_COUNT = 8
_MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def _is_prime(value):
    if value < 2:
        return False
    for small in _MR_BASES:
        if value % small == 0:
            return value == small
    odd = value - 1
    shift = 0
    while odd % 2 == 0:
        odd //= 2
        shift += 1
    for base in _MR_BASES:
        witness = pow(base, odd, value)
        if witness in (1, value - 1):
            continue
        for _ in range(shift - 1):
            witness = witness * witness % value
            if witness == value - 1:
                break
        else:
            return False
    return True


def _prime(seed, label, counter):
    for attempt in range(4096):
        candidate = int.from_bytes(
            hashlib.sha256(label + seed + counter.to_bytes(4, "big") + attempt.to_bytes(4, "big")).digest(),
            "big",
        )
        candidate |= (1 << (_KEY_BITS - 1)) | 1
        if _is_prime(candidate):
            return candidate
    raise ValueError("invalid seed")


def _l_function(value, modulus):
    return value // modulus


def _delta(count):
    return math.factorial(count)


def _coefficients(seed, threshold):
    values = []
    for degree in range(1, threshold):
        digest = hashlib.sha256(
            b"paithr-coeff|" + seed + threshold.to_bytes(2, "big") + degree.to_bytes(2, "big")
        ).digest()
        values.append(int.from_bytes(digest[:8], "big") | 1)
    return values


def _evaluate(coefficients, index):
    value = 0
    for coefficient in reversed(coefficients):
        value = value * index + coefficient
    return value


def keygen(seed, threshold, count):
    """Derive the Paillier modulus, generator and secret exponent."""
    if not isinstance(seed, (bytes, bytearray)) or len(seed) != 32:
        raise ValueError("invalid seed")
    seed = bytes(seed)
    if type(threshold) is not int or not (2 <= threshold <= 5):
        raise ValueError("invalid threshold")
    if type(count) is not int or not (threshold <= count <= _MAX_COUNT):
        raise ValueError("invalid count")
    first = _prime(seed, b"paithr-p|", 1)
    second = _prime(seed, b"paithr-q|", 2)
    if first == second:
        raise ValueError("invalid seed")
    modulus = first * second
    lam = (first - 1) * (second - 1) // math.gcd(first - 1, second - 1)
    square = modulus * modulus
    generator = 0
    for attempt in range(256):
        digest = hashlib.sha256(b"paithr-g|" + seed + bytes([attempt])).digest()
        candidate = int.from_bytes(digest, "big") % square
        if candidate <= 1 or math.gcd(candidate, modulus) != 1:
            continue
        lifted = pow(candidate, lam, square)
        helper = _l_function(lifted, modulus)
        if helper and math.gcd(helper, modulus) == 1:
            generator = candidate
            break
    if generator == 0:
        raise ValueError("invalid seed")
    helper = _l_function(pow(generator, lam, square), modulus)
    mu = pow(helper, -1, modulus)
    return {
        "seed": seed,
        "public": {
            "n": modulus,
            "g": generator,
            "mu": mu,
            "threshold": threshold,
            "count": count,
        },
        "secret": lam,
    }


def _check_public(public):
    if not isinstance(public, dict):
        raise ValueError("invalid public key")
    modulus = public.get("n")
    generator = public.get("g")
    helper = public.get("mu")
    if type(modulus) is not int or type(generator) is not int or type(helper) is not int:
        raise ValueError("invalid public key")
    if modulus < 3 or not (1 < generator < modulus * modulus):
        raise ValueError("invalid public key")
    if not (1 <= helper < modulus):
        raise ValueError("invalid public key")
    return public


def split_key(key):
    """Split the secret exponent into integer Shamir shares."""
    if not isinstance(key, dict) or "secret" not in key:
        raise ValueError("invalid key")
    public = _check_public(key["public"])
    threshold = public["threshold"]
    count = public["count"]
    secret = key["secret"]
    coefficients = [secret] + _coefficients(key["seed"], threshold)
    shares = [
        {"index": index, "value": _evaluate(coefficients, index)}
        for index in range(1, count + 1)
    ]
    commitments = [pow(public["g"], coefficient, public["n"] ** 2) for coefficient in coefficients]
    return {"shares": shares, "commitments": commitments}


def verify_share(public, commitments, share):
    """Check a share against the Feldman commitments."""
    _check_public(public)
    if not isinstance(commitments, (list, tuple)) or not commitments:
        raise ValueError("invalid commitment")
    if not isinstance(share, dict):
        raise ValueError("invalid share")
    index = share.get("index")
    value = share.get("value")
    if type(index) is not int:
        raise ValueError("invalid share")
    if index == 0:
        raise ValueError("invalid share")
    if type(value) is not int:
        raise ValueError("invalid share")
    if not (1 <= index <= public["count"]) or value < 0:
        return False
    square = public["n"] ** 2
    left = pow(public["g"], value, square)
    right = 1
    power = 1
    for commitment in commitments:
        right = right * pow(commitment, power, square) % square
        power = power * index % public["n"]
    return left == right


def encrypt(public, message, nonce):
    """Encrypt one small message with a deterministic randomiser."""
    _check_public(public)
    if type(message) is not int or not (0 <= message <= _MAX_MESSAGE):
        raise ValueError("invalid message")
    if not isinstance(nonce, (bytes, bytearray)) or len(nonce) != 16:
        raise ValueError("invalid nonce")
    modulus = public["n"]
    square = modulus * modulus
    salt = 1
    while True:
        digest = hashlib.sha256(b"paithr-nonce|" + bytes(nonce) + salt.to_bytes(4, "big")).digest()
        randomiser = int.from_bytes(digest, "big") % modulus
        if randomiser > 1 and math.gcd(randomiser, modulus) == 1:
            break
        salt += 1
    return pow(public["g"], message, square) * pow(randomiser, modulus, square) % square


def add_ciphertexts(public, left, right):
    """Homomorphically add two ciphertexts."""
    _check_public(public)
    square = public["n"] ** 2
    for value in (left, right):
        if type(value) is not int or not (1 <= value < square) or math.gcd(value, public["n"]) != 1:
            raise ValueError("invalid ciphertext")
    return left * right % square


def begin_decryption(public, ciphertext):
    """Stage 1: open a decryption session for one ciphertext."""
    _check_public(public)
    square = public["n"] ** 2
    if type(ciphertext) is not int or not (1 <= ciphertext < square):
        raise ValueError("invalid ciphertext")
    if math.gcd(ciphertext, public["n"]) != 1:
        raise ValueError("invalid ciphertext")
    return {
        "phase": "opened",
        "public": public,
        "ciphertext": ciphertext,
        "partials": [],
        "seen": [],
        "combined": None,
    }


def add_partial(state, share, commitments):
    """Stage 2: verify one share and record its partial decryption."""
    if not isinstance(state, dict) or state.get("phase") != "opened":
        raise ValueError("bad phase")
    public = state["public"]
    if not verify_share(public, commitments, share):
        raise ValueError("invalid share")
    index = share["index"]
    if index in state["seen"]:
        raise ValueError("duplicate share")
    delta = _delta(public["count"])
    partial = pow(state["ciphertext"], 2 * delta * share["value"], public["n"] ** 2)
    advanced = dict(state)
    advanced["partials"] = state["partials"] + [{"index": index, "value": partial}]
    advanced["seen"] = state["seen"] + [index]
    return advanced


def _lagrange(subset, index, delta):
    numerator = 1
    denominator = 1
    for other in subset:
        if other == index:
            continue
        numerator *= -other
        denominator *= index - other
    return delta * numerator // denominator


def seal_decryption(state):
    """Stage 3: combine enough partials into the lifted ciphertext."""
    if not isinstance(state, dict) or state.get("phase") != "opened":
        raise ValueError("bad phase")
    public = state["public"]
    if len(state["partials"]) < public["threshold"]:
        raise ValueError("not enough partials")
    square = public["n"] ** 2
    subset = [item["index"] for item in state["partials"]]
    delta = _delta(public["count"])
    combined = 1
    for item in state["partials"]:
        weight = _lagrange(subset, item["index"], delta)
        factor = pow(item["value"], abs(weight), square)
        if weight < 0:
            factor = pow(factor, -1, square)
        combined = combined * factor % square
    sealed = dict(state)
    sealed["combined"] = combined
    sealed["phase"] = "sealed"
    return sealed


def combine_decryption(state):
    """Stage 4: turn the lifted ciphertext into the plaintext message."""
    if not isinstance(state, dict) or state.get("phase") != "sealed":
        raise ValueError("bad phase")
    public = _check_public(state["public"])
    combined = state["combined"]
    modulus = public["n"]
    if type(combined) is not int or not (1 <= combined < modulus * modulus):
        raise ValueError("invalid combined value")
    delta = _delta(public["count"])
    lifted = _l_function(combined, modulus)
    message = lifted * public["mu"] % modulus
    message = message * pow(2 * delta * delta, -1, modulus) % modulus
    if not (0 <= message <= _MAX_MESSAGE):
        raise ValueError("invalid message")
    return message