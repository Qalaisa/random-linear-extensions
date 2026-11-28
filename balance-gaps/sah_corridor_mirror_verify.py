"""Reconstruct and verify two finite width-two examples using exact integers."""

from fractions import Fraction


def verify(head, center, expected):
    interchange = str.maketrans("12", "21")
    word = head + center + head[::-1].translate(interchange)
    lower, upper = [0], [0]
    for char in word:
        d = int(char)
        lower.append(lower[-1] + d//2)
        upper.append(upper[-1] + d%2)
    assert lower[-1] == upper[-1]
    assert all(l<u for l,u in zip(lower[1:-1],upper[1:-1]))
    n = len(word)
    a, b = lower[-1], n-lower[-1]
    # Infer the order relation on labels using the two extremal words.
    b_before_a = [0]*(a+1)
    a_before_b = [0]*(b+1)
    for i in range(1,a+1):
        for j in range(1,b+1):
            k=i+j-1
            if upper[k]<i:
                b_before_a[i]=j
            if lower[k]>=i:
                a_before_b[j]=i
    def legal(i,j):
        return 0<=i<=a and 0<=j<=b and j>=b_before_a[i] and i>=a_before_b[j]
    for i in range(a+1):
        for j in range(b+1):
            assert legal(i,j)==(lower[i+j]<=i<=upper[i+j])
    # Independent counts on ideals, followed by a sum over the possible
    # horizontal steps that take A_i before the j-th B element.
    front, back = {}, {}
    for i in range(a+1):
        for j in range(b+1):
            if legal(i,j):
                front[i,j]=(front.get((i-1,j),0)+front.get((i,j-1),0)
                            or int(i==j==0))
    for i in range(a,-1,-1):
        for j in range(b,-1,-1):
            if legal(i,j):
                back[i,j]=(back.get((i+1,j),0)+back.get((i,j+1),0)
                           or int((i,j)==(a,b)))
    total=front[a,b]
    assert total==back[0,0]
    highest=0
    witnesses=[]
    for i in range(1,a+1):
        event=0
        for j in range(1,b+1):
            event+=front.get((i-1,j-1),0)*back.get((i,j-1),0)
            minor=min(event,total-event)
            if minor>highest:
                highest,witnesses=minor,[]
            if minor==highest:
                witnesses.append((i,j))
    delta=Fraction(highest,total)
    assert delta==expected
    print(f"n={n} chains=({a},{b}) extensions={total} "
          f"small_side={highest} delta={delta} witnesses={witnesses}")
    return total, delta, witnesses


if __name__=="__main__":
    verify("13120312013201321003","3",Fraction(15348247,43997656))
    verify("1312031201320132100333002132031201320312","0",
           Fraction(13162174248109,37731007699840))
