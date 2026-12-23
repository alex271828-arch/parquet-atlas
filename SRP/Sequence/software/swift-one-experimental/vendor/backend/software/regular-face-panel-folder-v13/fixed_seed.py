"""Evaluate every signed construction at a proven finite set of circle-coordinate values."""
from collections import defaultdict
from functools import lru_cache
from flint import arb, ctx

from roots import (ADMISSIBILITY, approximate, classify, exact_bounds,
                   exact_number, physical_corner, validate_metric, validate_time, z)


@lru_cache(maxsize=1024)
def ball(text):
    from roots import algebraic_value
    value = algebraic_value(text)
    lo,hi = exact_bounds(value)
    return arb(lo).union(arb(hi))


class FixedEvaluator:
    def __init__(self, model):
        self.model = model
        self.guards = defaultdict(list)
        for op,a,b in model['assertions']:
            self.guards[max(a,b)].append((op,a,b))
        self.heights = {h['node']:(j,h['radicand']) for j,h in enumerate(model['heights'])}
        # Conservative dependence on the first k signed heights. The sign at
        # a sphere also inherits all dependencies of its squared radicand.
        self.prefix = []
        for i,(op,*args) in enumerate(model['nodes']):
            if i in self.heights:
                j,rad = self.heights[i]
                length = max(j+1,self.prefix[rad])
            elif op in ('+','-','*','/'):
                length = max(self.prefix[args[0]],self.prefix[args[1]])
            else:
                length = 0
            self.prefix.append(length)

    def excluded_prefix(self, seed, word, deadline):
        """Return a proven impossible sign prefix, or None for an undecided word."""
        values = []
        for i,(op,*args) in enumerate(self.model['nodes']):
            if i % 128 == 0:
                validate_time(deadline)
            if op=='int':
                value = arb(args[0])
            elif op=='var' and args[0].startswith('corner_'):
                value = ball(physical_corner(int(args[0][7:]))[1].sexpr())
            elif op=='var':
                bit,rad = self.heights[i]
                square = values[rad]
                if square<0:
                    return self.prefix[rad]
                value = square.nonnegative_part().sqrt()
                if word & (1<<bit):
                    value = -value
            elif op in ('seedcos','seedsin'):
                value = seed[args[0]][op=='seedsin']
            else:
                a,b = (values[k] for k in args)
                if op=='+': value = a+b
                elif op=='-': value = a-b
                elif op=='*': value = a*b
                elif op=='/':
                    if b.contains(0):
                        return None
                    value = a/b
                else: raise ValueError('Unknown fixed-value gate '+op)
            values.append(value)
            for relation,a,b in self.guards[i]:
                if relation=='=' and not values[a].overlaps(values[b]):
                    return max(self.prefix[a],self.prefix[b])
                if relation=='>' and values[a]<=values[b]:
                    return max(self.prefix[a],self.prefix[b])
        return None

    def evaluate(self, seed, word, deadline):
        values = []
        for i,(op,*args) in enumerate(self.model['nodes']):
            if i % 32 == 0:
                validate_time(deadline)
            if op=='int':
                value = z.RealVal(str(args[0]))
            elif op=='var' and args[0].startswith('corner_'):
                value = physical_corner(int(args[0][7:]))[1]
            elif op=='var':
                bit, rad = self.heights[i]
                square = values[rad]
                if z.is_true(z.simplify(square<0)):
                    return None
                height = z.simplify(z.Sqrt(square))
                if word & (1<<bit):
                    if z.is_true(z.simplify(square==0)):
                        return None  # This coincident sign was included under bit zero.
                    height = -height
                value = z.simplify(height)
            elif op in ('seedcos','seedsin'):
                value = seed[args[0]][op=='seedsin']
            else:
                a,b = [values[k] for k in args]
                if op=='+':
                    value = a+b
                elif op=='-':
                    value = a-b
                elif op=='*':
                    value = a*b
                elif op=='/':
                    if z.is_true(z.simplify(b==0)):
                        return None
                    value = a/b
                else:
                    raise ValueError('Unknown fixed-value gate '+op)
                value = z.simplify(value)
            if not exact_number(value):
                raise ArithmeticError('A fixed-value fold gate did not evaluate to a real algebraic number')
            values.append(value)
            for relation,a,b in self.guards[i]:
                if relation not in ('=','>'):
                    raise ValueError('Unknown fold relation')
                test = values[a]==values[b] if relation=='=' else values[a]>values[b]
                result = z.simplify(test)
                if z.is_false(result):
                    return None
                if not z.is_true(result):
                    raise ArithmeticError('An algebraic sign was not decided exactly')
        return {v:[values[g] for g in row] for v,row in zip(self.model['labels'],self.model['positions'])}


def enumerate_fixed(faces, model, deadline, state, seed_lists, notices, publish):
    evaluator = FixedEvaluator(model)
    word_count = 1 << len(model['heights'])
    exact_cover = [[[x.sexpr() for x in row] for row in seed] for seed in seed_lists]
    previous = state.get('fixed_seed_search',{})
    if previous.get('exact_seed_cover') != exact_cover:
        state['fixed_seed_search'] = dict(seed=0,word=0,words_per_seed=word_count,
            exact_seed_cover=exact_cover, reasons=notices, order='chronological_prefix',
            metric_rejections=0,interval_rejections=0,admissibility_rejections=0)
        # A run may have discovered bodies before a finite cover was available.
        # Keep these bodies and associate them with their exact new seed indices.
        for root in state['roots']:
            if root['exact_cos_sin'] not in exact_cover:
                raise ArithmeticError('New necessary cover omits an already accepted seed')
            root['cover_index'] = exact_cover.index(root['exact_cos_sin'])
    cursor = state['fixed_seed_search']
    # Existing incomplete searches used chronological heights as *low* bits.
    # Keep that order for their remaining words. New searches put early heights
    # first in the traversal, so whole rejected prefixes are contiguous.
    cursor.setdefault('order','legacy_ascending')
    done = cursor['seed']*word_count + cursor['word']
    cursor.setdefault('accepted_words',done-cursor['metric_rejections']-cursor['admissibility_rejections'])
    cursor.setdefault('evaluated_words',done)
    cursor.setdefault('skipped_words',0)
    cursor.setdefault('interval_blocks',cursor['interval_rejections'])
    cursor.setdefault('prefix_histogram',{})
    with ctx.workprec(192):
        ball_seeds = [[[ball(x.sexpr()) for x in row] for row in seed] for seed in seed_lists]
    def root_for(seed_index):
        return next((r for r in state['roots'] if r.get('cover_index')==seed_index),None)

    try:
        while cursor['seed'] < len(seed_lists):
            validate_time(deadline)
            i = cursor['seed']
            seed = seed_lists[i]
            root = root_for(i)
            if cursor['word'] == word_count:
                if root:
                    root['fiber_exhausted'] = True
                cursor['seed'] += 1
                cursor['word'] = 0
                publish('fixed seed fiber exhausted')
                continue
            h = len(model['heights'])
            index = cursor['word']
            word = (int(format(index,f'0{h}b')[::-1],2) if h and cursor['order']=='chronological_prefix'
                    else index)
            with ctx.workprec(192):
                prefix = evaluator.excluded_prefix(ball_seeds[i],word,deadline)
            advance = 1
            if prefix is not None and cursor['order']=='chronological_prefix':
                width = 1 << (h-prefix)
                advance = width-index%width
            pose = evaluator.evaluate(seed,word,deadline) if prefix is None else None
            state['checks'] += 1
            if prefix is not None:
                cursor['interval_rejections'] += advance
                cursor['interval_blocks'] += 1
                hist = cursor['prefix_histogram'].setdefault(str(prefix),{'blocks':0,'words':0})
                hist['blocks'] += 1
                hist['words'] += advance
            if pose is None:
                cursor['metric_rejections'] += advance
            else:
                validate_metric(pose,faces)
                failure,proof = classify(pose,faces)
                if failure is not None:
                    cursor['admissibility_rejections'] += 1
                else:
                    cursor['accepted_words'] += 1
                    if root is None:
                        root = dict(id=len(state['roots'])+1,cover_index=i,
                            exact_cos_sin=[[x.sexpr() for x in row] for row in seed],
                            rational_enclosures=[[exact_bounds(x) for x in row] for row in seed],
                            fiber_exhausted=False,realization_ids=[])
                        state['roots'].append(root)
                    exact = {str(v):[x.sexpr() for x in row] for v,row in pose.items()}
                    if not any(item['coordinates_exact']==exact for item in state['realizations']):
                        item = dict(id=len(state['realizations'])+1,root=root['id'],
                                    coordinates_exact=exact,
                                    coordinates_approx={str(v):[approximate(x) for x in row] for v,row in pose.items()},
                                    admissibility=ADMISSIBILITY,geometry=proof)
                        state['realizations'].append(item)
                        root['realization_ids'].append(item['id'])
            cursor['evaluated_words'] += 1
            cursor['skipped_words'] += advance-1
            cursor['word'] += advance
            total = i*word_count+cursor['word']
            if (total!=cursor['metric_rejections']+cursor['admissibility_rejections']+cursor['accepted_words']
                    or total!=cursor['evaluated_words']+cursor['skipped_words']):
                raise ArithmeticError('Signed prefix search did not conserve its covered word count')
            if cursor['evaluated_words']%16==0 or (pose is not None and root):
                publish('testing fixed seed lifts')
        state['global_search_complete'] = True
        return publish('complete')
    except TimeoutError:
        return publish('time_limit')
    except KeyboardInterrupt:
        return publish('interrupted')
