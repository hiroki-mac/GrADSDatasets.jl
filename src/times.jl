# GrADS-compatible date/time handling (port of timadd/gr2t/adtprs/rdtprs in gautil.c)

"A GrADS absolute date/time (minute resolution)."
struct GDate
    yr::Int
    mo::Int
    dy::Int
    hr::Int
    mn::Int
end

const MOSIZ = (31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
const MONTHS = ("jan", "feb", "mar", "apr", "may", "jun",
                "jul", "aug", "sep", "oct", "nov", "dec")

"Leap year test; always false for the 365-day calendar."
qleap(y::Integer, cal365::Bool) = !cal365 && (y % 4 == 0 && (y % 100 != 0 || y % 400 == 0))

mosiz(mo, yr, cal365) = (mo == 2 && qleap(yr, cal365)) ? 29 : MOSIZ[mo]

"""
    timadd(d, yr, mo, dy, hr, mn, cal365)

Add an offset to a date, following GrADS' `timadd` exactly
(months/years first, then minutes/hours/days with normalization).
"""
function timadd(d::GDate, oyr, omo, ody, ohr, omn, cal365::Bool)
    yr = d.yr + oyr
    mo = d.mo + omo
    while mo > 12
        mo -= 12
        yr += 1
    end
    mn = d.mn + omn
    hr = d.hr + ohr
    dy = d.dy + ody
    if mn > 59
        i = mn ÷ 60
        hr += i
        mn -= i * 60
    end
    if hr > 23
        i = hr ÷ 24
        dy += i
        hr -= i * 24
    end
    cont = true
    while dy > MOSIZ[mo] && cont
        if mo == 2 && qleap(yr, cal365)
            if dy == 29
                cont = false
            else
                dy -= 29
                mo += 1
            end
        else
            dy -= MOSIZ[mo]
            mo += 1
        end
        while mo > 12
            mo -= 12
            yr += 1
        end
    end
    GDate(yr, mo, dy, hr, mn)
end

"TDEF definition: start date and increment (months OR minutes, as in GrADS)."
struct TDef
    n::Int
    start::GDate
    moincr::Int   # yr*12 + mo
    mnincr::Int   # dy*1440 + hr*60 + mn
    incrstr::String
end

"Date of time step `t` (1-based), as GrADS' gr2t does for integer grid values."
function gr2t(td::TDef, t::Integer, cal365::Bool)
    if td.mnincr > 0
        return timadd(td.start, 0, 0, 0, 0, td.mnincr * (t - 1), cal365)
    else
        nmo = td.moincr * (t - 1)
        return timadd(td.start, 0, nmo, 0, 0, 0, cal365)
    end
end

# days since 0000-03-01-like epoch; only differences are used
function daycount(yr::Int, mo::Int, dy::Int, cal365::Bool)
    if cal365
        cum = (0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334)
        return 365 * yr + cum[mo] + dy
    else
        # proleptic Gregorian, days from civil (Howard Hinnant's algorithm)
        y = mo <= 2 ? yr - 1 : yr
        era = fld(y, 400)
        yoe = y - era * 400
        mp = mod(mo + 9, 12)
        doy = (153 * mp + 2) ÷ 5 + dy - 1
        doe = yoe * 365 + yoe ÷ 4 - yoe ÷ 100 + doy
        return era * 146097 + doe
    end
end

"Absolute minute count of a date (arbitrary epoch, consistent within one calendar)."
absminutes(d::GDate, cal365::Bool) = daycount(d.yr, d.mo, d.dy, cal365) * 1440 + d.hr * 60 + d.mn

"Day of year as GrADS computes it for %j3."
function dayofyear(d::GDate, cal365::Bool)
    doy = d.dy
    for m in 1:(d.mo-1)
        doy += MOSIZ[m]
        m == 2 && qleap(d.yr, cal365) && (doy += 1)
    end
    doy
end

"""
    parse_gtime(s; default=nothing) -> GDate

Parse a GrADS absolute date/time such as `00:00Z02JAN0001`, `12z1jan1959`,
`3jan1989`, `jan1880`.
"""
function parse_gtime(s::AbstractString, cal365::Bool=false)
    str = lowercase(strip(s))
    i = firstindex(str)
    n = lastindex(str)
    hr = 0; mn = 0; dy = 1
    readint() = begin
        j = i
        while j <= n && isdigit(str[j])
            j += 1
        end
        j == i && error("Invalid GrADS date/time: $s")
        v = parse(Int, str[i:j-1])
        i = j
        v
    end
    if i <= n && isdigit(str[i])
        val = readint()
        if i <= n && (str[i] == ':' || str[i] == 'z')
            val > 23 && error("Invalid GrADS date/time (hour > 23): $s")
            hr = val
            if str[i] == ':'
                i += 1
                mn = readint()
                mn > 59 && error("Invalid GrADS date/time (minute > 59): $s")
                (i <= n && str[i] == 'z') || error("Invalid GrADS date/time ('z' missing): $s")
            end
            i += 1
            if i <= n && isdigit(str[i])
                dy = readint()
            end
        else
            dy = val
        end
    end
    i + 2 <= n || error("Invalid GrADS date/time (month missing): $s")
    mo = findfirst(==(str[i:i+2]), MONTHS)
    mo === nothing && error("Invalid GrADS date/time (month): $s")
    i += 3
    i <= n || error("Invalid GrADS date/time (year missing): $s")
    fullyear = i + 2 <= n && isdigit(str[i+2])
    yr = readint()
    if !fullyear
        yr < 50 ? (yr += 2000) : yr < 100 ? (yr += 1900) : nothing
    end
    dy > mosiz(mo, yr, cal365) && error("Invalid GrADS date/time (day): $s")
    GDate(yr, mo, dy, hr, mn)
end

"Parse a GrADS time increment like `1dy`, `6hr`, `1mo`, `1dy12hr`. Returns (yr,mo,dy,hr,mn)."
function parse_gincr(s::AbstractString)
    str = lowercase(strip(s))
    yr = mo = dy = hr = mn = 0
    found = false
    for m in eachmatch(r"(\d+)([a-z]{2})", str)
        found = true
        v = parse(Int, m.captures[1])
        u = m.captures[2]
        if u == "yr"
            yr = v
        elseif u == "mo"
            mo = v
        elseif u == "dy"
            dy = v
        elseif u == "hr"
            hr = v
        elseif u == "mn"
            mn = v
        else
            error("Invalid GrADS time increment: $s")
        end
    end
    found || error("Invalid GrADS time increment: $s")
    (yr, mo, dy, hr, mn)
end

cfstring(d::GDate) = string(lpad(d.yr, 4, '0'), "-", lpad(d.mo, 2, '0'), "-", lpad(d.dy, 2, '0'),
                            " ", lpad(d.hr, 2, '0'), ":", lpad(d.mn, 2, '0'), ":00")
