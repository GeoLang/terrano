use crate::{Error, Raster};

const TRUE_VALUE: f64 = 1.0;
const FALSE_VALUE: f64 = 0.0;

fn from_bool(hit: bool) -> f64 {
    if hit { TRUE_VALUE } else { FALSE_VALUE }
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum BinOp {
    Add,
    Sub,
    Mul,
    Div,
    Less,
    LessOrEqual,
    Greater,
    GreaterOrEqual,
    Equal,
    NotEqual,
}
const COMPARISONS: [(&str, BinOp); 6] = [
    ("<=", BinOp::LessOrEqual),
    (">=", BinOp::GreaterOrEqual),
    ("==", BinOp::Equal),
    ("!=", BinOp::NotEqual),
    ("<", BinOp::Less),
    (">", BinOp::Greater),
];

impl BinOp {
    fn eval(self, a: f64, b: f64) -> f64 {
        if a.is_nan() || b.is_nan() {
            return f64::NAN;
        }
        match self {
            BinOp::Add => a + b,
            BinOp::Sub => a - b,
            BinOp::Mul => a * b,
            BinOp::Div => a / b,
            BinOp::Less => from_bool(a < b),
            BinOp::LessOrEqual => from_bool(a <= b),
            BinOp::Greater => from_bool(a > b),
            BinOp::GreaterOrEqual => from_bool(a >= b),
            BinOp::Equal => from_bool(a == b),
            BinOp::NotEqual => from_bool(a != b),
        }
    }
}

#[derive(Debug, Clone, Copy)]
enum Func {
    Sqrt,
    Abs,
    Min,
    Max,
    Pow,
    Log,
    Exp,
    Sin,
    Cos,
    Tan,
    Atan,
    Floor,
    Where,
}

const FUNCS: [(&str, Func, usize); 13] = [
    ("sqrt", Func::Sqrt, 1),
    ("abs", Func::Abs, 1),
    ("min", Func::Min, 2),
    ("max", Func::Max, 2),
    ("pow", Func::Pow, 2),
    ("log", Func::Log, 1),
    ("exp", Func::Exp, 1),
    ("sin", Func::Sin, 1),
    ("cos", Func::Cos, 1),
    ("tan", Func::Tan, 1),
    ("atan", Func::Atan, 1),
    ("floor", Func::Floor, 1),
    ("where", Func::Where, 3),
];
const MAX_ARITY: usize = 3;

impl Func {
    fn lookup(name: &str) -> Option<(Func, usize)> {
        FUNCS
            .iter()
            .find(|(n, ..)| *n == name)
            .map(|(_, f, arity)| (*f, *arity))
    }
    fn eval(self, args: &[f64]) -> f64 {
        if args.iter().any(|a| a.is_nan()) {
            return f64::NAN;
        }
        match self {
            Func::Sqrt => args[0].sqrt(),
            Func::Abs => args[0].abs(),
            Func::Min => args[0].min(args[1]),
            Func::Max => args[0].max(args[1]),
            Func::Pow => args[0].powf(args[1]),
            Func::Log => args[0].ln(),
            Func::Exp => args[0].exp(),
            Func::Sin => args[0].sin(),
            Func::Cos => args[0].cos(),
            Func::Tan => args[0].tan(),
            Func::Atan => args[0].atan(),
            Func::Floor => args[0].floor(),
            Func::Where => {
                if args[0] == FALSE_VALUE {
                    args[2]
                } else {
                    args[1]
                }
            }
        }
    }
}

enum Expr {
    Band(usize),
    Lit(f64),
    Neg(Box<Expr>),
    Bin(BinOp, Box<Expr>, Box<Expr>),
    Call(Func, Vec<Expr>),
}

fn eval(expr: &Expr, bands: &[f64]) -> f64 {
    match expr {
        Expr::Band(i) => bands[*i],
        Expr::Lit(v) => *v,
        Expr::Neg(inner) => -eval(inner, bands),
        Expr::Bin(op, a, b) => op.eval(eval(a, bands), eval(b, bands)),
        Expr::Call(func, args) => {
            let mut vals = [f64::NAN; MAX_ARITY];
            for (slot, arg) in vals.iter_mut().zip(args) {
                *slot = eval(arg, bands);
            }
            func.eval(&vals[..args.len()])
        }
    }
}

#[derive(Clone, PartialEq)]
enum Tok {
    Num(f64),
    Name(String),
    Sym(char),
    Comparison(BinOp),
}

fn comparison_text(op: BinOp) -> &'static str {
    COMPARISONS
        .iter()
        .find(|(_, candidate)| *candidate == op)
        .map(|(text, _)| *text)
        .expect("a comparison token holds a comparison")
}

fn describe(tok: &Tok) -> String {
    match tok {
        Tok::Num(v) => format!("{v}"),
        Tok::Name(n) => n.clone(),
        Tok::Sym(c) => format!("'{c}'"),
        Tok::Comparison(op) => format!("'{}'", comparison_text(*op)),
    }
}

fn parse_err(detail: String) -> Error {
    Error::InvalidInput(format!("band math: {detail}"))
}
fn starts_with(chars: &[char], at: usize, text: &str) -> bool {
    text.chars()
        .enumerate()
        .all(|(offset, c)| chars.get(at + offset) == Some(&c))
}

fn lex(src: &str) -> Result<Vec<Tok>, Error> {
    let chars: Vec<char> = src.chars().collect();
    let mut toks = Vec::new();
    let mut i = 0;
    while i < chars.len() {
        let c = chars[i];
        if c.is_whitespace() {
            i += 1;
        } else if c.is_ascii_digit() || c == '.' {
            let start = i;
            while i < chars.len() && (chars[i].is_ascii_digit() || chars[i] == '.') {
                i += 1;
            }
            let text: String = chars[start..i].iter().collect();
            let v = text
                .parse::<f64>()
                .map_err(|_| parse_err(format!("bad number {text}")))?;
            toks.push(Tok::Num(v));
        } else if c.is_ascii_alphabetic() {
            let start = i;
            while i < chars.len() && (chars[i].is_ascii_alphanumeric() || chars[i] == '_') {
                i += 1;
            }
            toks.push(Tok::Name(chars[start..i].iter().collect()));
        } else if "+-*/(),".contains(c) {
            toks.push(Tok::Sym(c));
            i += 1;
        } else if let Some((text, op)) = COMPARISONS
            .iter()
            .find(|(text, _)| starts_with(&chars, i, text))
        {
            toks.push(Tok::Comparison(*op));
            i += text.len();
        } else {
            return Err(parse_err(format!("unexpected character '{c}'")));
        }
    }
    Ok(toks)
}

// 500 brackets inside each other overflow a 2 MiB thread stack in a debug build
const MOST_NESTING: usize = 100;

struct Parser<'a> {
    toks: &'a [Tok],
    pos: usize,
    bands: usize,
    nesting: usize,
}

impl Parser<'_> {
    fn peek_sym(&self) -> Option<char> {
        match self.toks.get(self.pos) {
            Some(Tok::Sym(c)) => Some(*c),
            _ => None,
        }
    }

    fn eat_sym(&mut self, c: char) -> bool {
        let hit = self.peek_sym() == Some(c);
        if hit {
            self.pos += 1;
        }
        hit
    }

    fn expect_sym(&mut self, c: char) -> Result<(), Error> {
        match self.toks.get(self.pos) {
            Some(Tok::Sym(s)) if *s == c => {
                self.pos += 1;
                Ok(())
            }
            Some(other) => Err(parse_err(format!(
                "expected '{c}', got {}",
                describe(other)
            ))),
            None => Err(parse_err(format!("expected '{c}', expression ends"))),
        }
    }

    fn peek_comparison(&self) -> Option<BinOp> {
        match self.toks.get(self.pos) {
            Some(Tok::Comparison(op)) => Some(*op),
            _ => None,
        }
    }
    fn expr(&mut self) -> Result<Expr, Error> {
        let mut left = self.additive()?;
        while let Some(op) = self.peek_comparison() {
            self.pos += 1;
            let right = self.additive()?;
            left = Expr::Bin(op, Box::new(left), Box::new(right));
        }
        Ok(left)
    }

    fn additive(&mut self) -> Result<Expr, Error> {
        let mut left = self.term()?;
        while let Some(c @ ('+' | '-')) = self.peek_sym() {
            self.pos += 1;
            let right = self.term()?;
            let op = if c == '+' { BinOp::Add } else { BinOp::Sub };
            left = Expr::Bin(op, Box::new(left), Box::new(right));
        }
        Ok(left)
    }

    fn term(&mut self) -> Result<Expr, Error> {
        let mut left = self.unary()?;
        while let Some(c @ ('*' | '/')) = self.peek_sym() {
            self.pos += 1;
            let right = self.unary()?;
            let op = if c == '*' { BinOp::Mul } else { BinOp::Div };
            left = Expr::Bin(op, Box::new(left), Box::new(right));
        }
        Ok(left)
    }

    fn unary(&mut self) -> Result<Expr, Error> {
        self.nesting += 1;
        if self.nesting > MOST_NESTING {
            return Err(parse_err(format!(
                "more than {MOST_NESTING} brackets, functions and minus signs inside each other"
            )));
        }
        let value = if self.eat_sym('-') {
            Expr::Neg(Box::new(self.unary()?))
        } else {
            self.atom()?
        };
        self.nesting -= 1;
        Ok(value)
    }

    fn atom(&mut self) -> Result<Expr, Error> {
        let tok = self
            .toks
            .get(self.pos)
            .cloned()
            .ok_or_else(|| parse_err("expression ends where a value is due".into()))?;
        self.pos += 1;
        match tok {
            Tok::Num(v) => Ok(Expr::Lit(v)),
            Tok::Sym('(') => {
                let inner = self.expr()?;
                self.expect_sym(')')?;
                Ok(inner)
            }
            Tok::Name(name) => self.named(name),
            other => Err(parse_err(format!(
                "expected a value, got {}",
                describe(&other)
            ))),
        }
    }

    fn named(&mut self, name: String) -> Result<Expr, Error> {
        if let Some((func, arity)) = Func::lookup(&name) {
            self.expect_sym('(')?;
            let mut args = vec![self.expr()?];
            while self.eat_sym(',') {
                args.push(self.expr()?);
            }
            self.expect_sym(')')?;
            if args.len() != arity {
                return Err(parse_err(format!(
                    "{name} takes {arity} arguments, got {}",
                    args.len()
                )));
            }
            return Ok(Expr::Call(func, args));
        }
        if let Some(index) = name.strip_prefix('b').and_then(|d| d.parse::<usize>().ok()) {
            self.bands = self.bands.max(index + 1);
            return Ok(Expr::Band(index));
        }
        if self.peek_sym() == Some('(') {
            return Err(parse_err(format!("unknown function {name}")));
        }
        Err(parse_err(format!("unknown name {name}")))
    }
}

pub struct BandMath {
    root: Expr,
    bands: usize,
}

impl BandMath {
    pub fn new(expr: &str) -> Result<BandMath, Error> {
        let toks = lex(expr)?;
        let mut parser = Parser {
            toks: &toks,
            pos: 0,
            bands: 0,
            nesting: 0,
        };
        let root = parser.expr()?;
        if let Some(tok) = parser.toks.get(parser.pos) {
            return Err(parse_err(format!("trailing {}", describe(tok))));
        }
        Ok(BandMath {
            root,
            bands: parser.bands,
        })
    }

    pub fn bands_read(&self) -> usize {
        self.bands
    }

    pub fn value(&self, bands: &[f64]) -> f64 {
        eval(&self.root, bands)
    }

    pub fn apply(&self, bands: &[Raster]) -> Result<Raster, Error> {
        let Some(read) = bands.get(..self.bands) else {
            return Err(Error::InvalidInput(format!(
                "the formula reads b{}, and the last band of the raster is b{}",
                self.bands - 1,
                bands.len() as i64 - 1
            )));
        };
        let first = bands
            .first()
            .ok_or_else(|| Error::InvalidInput("band math needs a band".into()))?;
        let is_same_size =
            |band: &Raster| band.width() == first.width() && band.height() == first.height();
        if !read.iter().all(is_same_size) {
            return Err(Error::IncompatibleRasters);
        }
        let mut values = vec![f64::NAN; self.bands];
        let data = (0..first.data().len())
            .map(|cell| {
                for (value, band) in values.iter_mut().zip(read) {
                    let raw = band.data()[cell];
                    *value = if band.is_nodata(raw) { f64::NAN } else { raw };
                }
                self.value(&values)
            })
            .collect();
        Raster::from_vec(
            first.width(),
            first.height(),
            data,
            first.cell_size,
            f64::NAN,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn band(values: [f64; 3]) -> Raster {
        Raster::from_vec(3, 1, values.to_vec(), 1.0, -9999.0).unwrap()
    }

    fn computed(formula: &str) -> Vec<f64> {
        let bands = [band([1.0, 4.0, -9999.0]), band([3.0, 4.0, 5.0])];
        let result = BandMath::new(formula).unwrap().apply(&bands);
        result.unwrap().into_data()
    }

    #[test]
    fn a_formula_reads_the_bands_and_keeps_empty_cells_empty() {
        let index = computed("(b1 - b0) / (b1 + b0)");
        assert_eq!(index[..2], [0.5, 0.0]);
        assert!(index[2].is_nan());
        assert_eq!(computed("where(b1 >= 4, 10, -b1)"), [-3.0, 10.0, 10.0]);
        assert_eq!(computed("max(b1, 2 * 2) + pow(2, 3)"), [12.0, 12.0, 13.0]);
    }

    #[test]
    fn a_wrong_formula_says_what_is_wrong() {
        let reason = |formula: &str| match BandMath::new(formula) {
            Ok(_) => panic!("{formula} was not refused"),
            Err(error) => error.to_string(),
        };
        assert!(reason("b0 +").contains("expression ends where a value is due"));
        assert!(reason("sin(b0, 1)").contains("sin takes 1 arguments, got 2"));
        assert!(reason("ndvi").contains("unknown name ndvi"));
        let missing = BandMath::new("b2").unwrap().apply(&[band([0.0; 3])]);
        let missing = missing.unwrap_err().to_string();
        assert!(missing.contains("the formula reads b2, and the last band of the raster is b0"));
    }
}
