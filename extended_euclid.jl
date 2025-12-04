function extended_euclid(a::Int, b::Int)
    if b == 0
        return (a, 1, 0)
    else
        d, x1, y1 = extended_euclid(b, a % b)
        x = y1
        y = x1 - (a ÷ b) * y1
        return (d, x, y)
    end
end