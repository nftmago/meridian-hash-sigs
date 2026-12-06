#!/usr/bin/env python3
"""Compare this release's ARM SHA-256 compression cores symbolically (Python stdlib).

The checker interprets the straight-line assignment statements and function-like
macros extracted from src/sha256.c. Each intrinsic application is a term with
its exact operand terms. No sample hashes or ARM hardware are needed. Equality
assumes deterministic ARM intrinsic semantics, correct loads/stores and the
specified big-endian conversions. This is a source-level, truncated-compression
check, not a compiler, CPU, full signer, or security proof.
"""
import ast
import re
from collections import Counter
from dataclasses import dataclass
from pathlib import Path


class CheckError(Exception):
    pass


def require(condition, reason):
    if not condition:
        raise CheckError(reason)


def function_body(source, name):
    # The first definition is the ARM branch, preceding the scalar fallback.
    definition = re.search(r'\bvoid\s+' + re.escape(name) + r'\s*\([^;{}]*\)\s*\{', source)
    require(definition is not None, f"No definition of {name}")
    depth = 1
    for pos in range(definition.end(), len(source)):
        depth += (source[pos] == '{') - (source[pos] == '}')
        if depth == 0:
            return source[definition.end():pos]
    raise CheckError(f"Unclosed {name}")


def expand_macros(body):
    body = re.sub(r'\\\r?\n', ' ', body)
    definitions = {}

    def record(match):
        name, args, text = match.groups()
        definitions[name] = ([arg.strip() for arg in args.split(',')], text)
        return ''

    body = re.sub(r'#define\s+(\w+)\(([^)]*)\)\s+do\s*\{([^{}]*)\}\s*while\s*\(0\)', record, body)
    body = re.sub(r'#undef\s+\w+', '', body)
    for name, (parameters, statements) in definitions.items():
        def substitute(match):
            args = [arg.strip() for arg in match.group(1).split(',')]
            require(len(args) == len(parameters), f"Wrong arity for {name}")
            bindings = dict(zip(parameters, args))
            return re.sub(r'\b\w+\b', lambda m: bindings.get(m[0], m[0]), statements)
        body = re.sub(r'\b' + name + r'\(([^()]*)\)\s*;', substitute, body)
    return body


@dataclass(frozen=True)
class Address:
    name: str
    offset: int = 0


OPS = {
    'vsha256hq_u32': 'H', 'vsha256h2q_u32': 'H2',
    'vsha256su0q_u32': 'SU0', 'vsha256su1q_u32': 'SU1',
    'vaddq_u32': 'add', 'vrev32q_u8': 'rev32',
}


class Graph:
    def __init__(self):
        self.nodes = {}
        self.events = Counter()

    def term(self, op, *args):
        key = (op, *args)
        if key not in self.nodes:
            self.nodes[key] = len(self.nodes) + 1
        node = self.nodes[key]
        if op in ('H', 'H2', 'SU0', 'SU1'):
            self.events[node] += 1
        return node


def split_declarations(text):
    depth = start = 0
    for i, char in enumerate(text):
        depth += (char == '(') - (char == ')')
        if char == ',' and depth == 0:
            yield text[start:i].strip()
            start = i + 1
    yield text[start:].strip()


def interpret(body, graph, env, memory):
    def evaluate(expr):
        if isinstance(expr, ast.Name):
            return env[expr.id]
        if isinstance(expr, ast.Constant) and isinstance(expr.value, int):
            return expr.value
        if isinstance(expr, ast.BinOp) and isinstance(expr.op, ast.Add):
            ptr, offset = evaluate(expr.left), evaluate(expr.right)
            require(isinstance(ptr, Address), "Expected pointer addition")
            return Address(ptr.name, ptr.offset + offset)
        if isinstance(expr, ast.Call) and isinstance(expr.func, ast.Name):
            name = expr.func.id
            args = [evaluate(arg) for arg in expr.args]
            if name in OPS:
                return graph.term(OPS[name], *args)
            if name in ('vld1q_u8', 'vld1q_u32'):
                return memory[args[0]]
            if name in ('vreinterpretq_u8_u32', 'vreinterpretq_u32_u8'):
                return args[0]
            if name in ('vst1q_u32', 'vst1q_u8'):
                memory[args[0]] = args[1]
                return None
        raise CheckError(f"Unsupported expression: {ast.dump(expr)}")

    for stmt in expand_macros(body).split(';'):
        stmt = stmt.strip()
        if not stmt:
            continue
        declaration = stmt.startswith('uint32x4_t ')
        assignments = split_declarations(stmt[len('uint32x4_t '):]) if declaration else (stmt,)
        for assignment in assignments:
            if '=' not in assignment:
                if declaration:
                    require(assignment.isidentifier(), "Unsupported vector declaration")
                else:
                    evaluate(ast.parse(assignment, mode='eval').body)
                continue
            left, right = (x.strip() for x in assignment.split('=', 1))
            node = evaluate(ast.parse(right, mode='eval').body)
            if left.startswith('*'):
                memory[env[left[1:]]] = node
            else:
                name = re.fullmatch(r'\(?([A-Za-z_]\w*)\)?', left)
                require(name is not None, f"Unsupported write {left}")
                env[name[1]] = node


def reference(graph, words, iv0, iv1, constants):
    """ARM four-round groups in SHA-256 order; record the low feed-forward only."""
    reg = list(words)
    lo, hi = iv0, iv1
    for group in range(16):
        i = group % 4
        wk = graph.term('add', reg[i], constants[group])
        old_lo = lo
        lo = graph.term('H', lo, hi, wk)
        if group < 15:
            hi = graph.term('H2', hi, old_lo, wk)
        if group < 12:
            first = graph.term('SU0', reg[i], reg[(i + 1) % 4])
            reg[i] = graph.term('SU1', first, reg[(i + 2) % 4], reg[(i + 3) % 4])
    return graph.term('add', lo, iv0)


def check_core(source, lanes):
    graph = Graph()
    constants = [graph.term('constant quartet', i) for i in range(16)]
    memory = {Address('K', 4 * i): value for i, value in enumerate(constants)}
    iv0, iv1 = graph.term('iv-low'), graph.term('iv-high')
    env = {'iv0': iv0, 'iv1': iv1, 'SHA256_K': Address('K')}
    expected = []
    stock = function_body(source, 'sha256_compress')
    for lane in range(lanes):
        block = Address(f'block{lane}')
        words = []
        for j in range(4):
            chunk = graph.term('input chunk', lane, j)
            memory[Address(block.name, 16 * j)] = chunk
            words.append(graph.term('rev32', chunk))
        expected.append(reference(graph, words, iv0, iv1, constants))
        state = Address(f'state{lane}')
        memory[state], memory[Address(state.name, 4)] = iv0, iv1
        interpret(stock, graph, {'st': state, 'blk': block, 'SHA256_K': Address('K')}, memory)
        require(memory[state] == expected[-1], f"Stock ARM low result disagrees in lane {lane}")
        for j, word in enumerate(words):
            env[f'w{lane}{j}'] = word
        env[f'out{lane}'] = Address(f'output{lane}')

    graph.events.clear()
    for lane in range(lanes):
        reference(graph, [env[f'w{lane}{j}'] for j in range(4)], iv0, iv1, constants)
    wanted_events = graph.events.copy()
    graph.events.clear()
    interpret(function_body(source, f'sha256_core_x{lanes}_words'), graph, env, memory)
    require(graph.events == wanted_events, f"{lanes}-lane round or schedule operands differ")
    require(all(memory[env[f'out{i}']] == expected[i] for i in range(lanes)),
            f"{lanes}-lane feed-forward or lane routing differs")

    # Check the full body of the wrapper supplying memory blocks to the word core.
    # Register-packed callers construct these four word quartets separately.
    wrapper = function_body(source, f'sha256_compress_x{lanes}_trunc16')
    args = ['vld1q_u32(iv)', 'vld1q_u32(iv+4)']
    args += [f'vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(b{i}+{16*j})))'
             for i in range(lanes) for j in range(4)]
    args += [f'&a{i}' for i in range(lanes)]
    declaration = 'uint32x4_t ' + ','.join(f'a{i}' for i in range(lanes)) + ';'
    call = f'sha256_core_x{lanes}_words(' + ','.join(args) + ');'
    stores = ''.join(f'vst1q_u8(out{i},vrev32q_u8(vreinterpretq_u8_u32(a{i})));'
                     for i in range(lanes))
    require(''.join(wrapper.split()) == ''.join((declaration + call + stores).split()),
            f"{lanes}-lane wrapper load, byte order, or output differs")


def integer_root(value, degree):
    low, high = 0, 1 << (1 + value.bit_length() // degree)
    while high - low > 1:
        middle = (low + high) // 2
        if middle ** degree <= value:
            low = middle
        else:
            high = middle
    return low


def check_constants(source):
    primes = [p for p in range(2, 312) if all(p % d for d in range(2, integer_root(p, 2) + 1))]
    for name, degree, n in [('SHA256_K', 3, 64), ('SHA256_IV', 2, 8)]:
        match = re.search(r'\b' + name + r'\[\d+\]\s*=\s*\{([^}]+)\}', source)
        require(match is not None, f"Missing {name}")
        words = [int(s.strip().rstrip('uU'), 0) for s in match[1].split(',') if s.strip()]
        expected = [integer_root(p << (32 * degree), degree) % (1 << 32) for p in primes[:n]]
        require(words == expected, f"{name} differs from prime-root definition")


def check_encoder_wrappers(source):
    """Check complete ARM input/output wiring for both four-lane encoder wrappers.

    The independent 40-byte message specification is h_msg || BE32(counter) ||
    BE32(block). The first eight words are shared; the next quartet has the two
    counters, the padding bit, and zero. The final quartet ends in 320 bits.
    """
    for first in (True, False):
        name = 'bgs_sha256_enc_block0_x4_impl' if first else 'bgs_sha256_enc_blocks_x4_impl'
        body = function_body(source, name)
        require(body.count('#if BGS_USE_ARM_SHA2') == 1 and body.count('#else') == 1,
                f"Expected one ARM branch in {name}")
        arm = body.split('#if BGS_USE_ARM_SHA2')[1].split('#else')[0]
        fixed_counter = '0' if first else 'ctr'
        varying = 'ctr_base' if first else 'blk_start'
        word_index = 0 if first else 1
        expected = """
            const uint32x4_t iv0=vld1q_u32(SHA256_IV);
            const uint32x4_t iv1=vld1q_u32(SHA256_IV+4);
            const uint32x4_t m0=vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(h_msg)));
            const uint32x4_t m1=vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(h_msg+16)));
        """
        expected += f'const uint32_t m2_a[4]={{{fixed_counter},0,0x80000000u,0}};'
        expected += """
            const uint32_t m3_a[4]={0,0,0,40u*8u};
            const uint32x4_t m2_base=vld1q_u32(m2_a);
            const uint32x4_t m3=vld1q_u32(m3_a);
            uint32x4_t a0,a1,a2,a3;
        """
        args = ['iv0', 'iv1']
        for k in range(4):
            args.extend(('m0', 'm1', f'vsetq_lane_u32({varying}+{k}u,m2_base,{word_index})', 'm3'))
        args.extend(f'&a{k}' for k in range(4))
        expected += 'sha256_core_x4_words(' + ','.join(args) + ');ctx->ops_count+=4;'
        if first:
            expected += ''.join(f'v32[{k}]=vgetq_lane_u32(a{k},0);' for k in range(4))
        expected += ''.join(f'vst1q_u8(out[{k}],vrev32q_u8(vreinterpretq_u8_u32(a{k})));'
                            for k in range(4))
        require(''.join(arm.split()) == ''.join(expected.split()), f"Encoder message or output wiring differs in {name}")


def main():
    path = Path(__file__).resolve().parents[2] / 'src' / 'sha256.c'
    source = re.sub(r'/\*.*?\*/|//[^\n]*', '', path.read_text(), flags=re.S)
    check_constants(source)
    print("PASS 64 SHA-256 K words and 8 IV words match exact prime-root definitions")
    for lanes in (2, 4):
        check_core(source, lanes)
        print(f"PASS {lanes} lanes: per lane 16 H, 15 H2, 12 SU0, 12 SU1; "
              "all operand DAGs, truncated feed-forward, and byte-wrapper endpoints agree")
    check_encoder_wrappers(source)
    print("PASS FTS encoder first-block and continuation wrappers: four lanes, counter/block words, "
          "40-byte padding, first digest word, and big-endian endpoints")
    wrong, changed = re.subn(r'\*out3\s*=\s*vaddq_u32\(a3,\s*iv0\)',
                             '*out3 = vaddq_u32(a2, iv0)', source, count=1)
    require(changed == 1, "Negative control did not change the source")
    try:
        check_core(wrong, 4)
    except CheckError as e:
        print(f"PASS wrong-lane negative control rejected ({e})")
    else:
        raise CheckError("Wrong-lane negative control unexpectedly passed")


if __name__ == '__main__':
    main()
