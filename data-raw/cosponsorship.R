# builds data/cosponsorship.RData
# usage: Rscript data-raw/cosponsorship.R <cosponsorship_senate.csv> <output .RData>
# the csv has one row per name on a senate bill: the sponsor and cosponsor
# records of fowler (2006) joined to the policy agendas subtopic of each bill
# from the congressional bills project of adler and wilkerson
args = commandArgs(trailingOnly = TRUE)
d = read.csv(args[1], colClasses = c(legislator = "character", policy_area = "character"))
d = d[d$session %in% 105:108 & !is.na(d$policy_area), ]
d = d[!duplicated(d[, c("session", "name", "bill")]), ]
congresses = sort(unique(d$session))

# one row per senator and congress; a senator is keyed by name, so a party
# switcher (two icpsr ids in the source) stays one person
roster = d[!duplicated(d[, c("session", "name")]), c("session", "legislator", "name", "party")]
roster = roster[order(roster$name, roster$session), ]

# senators seen in at least two congresses, subtopics with a bill in every congress
n_congress = table(roster$name)
keep_name = names(n_congress)[n_congress >= 2]
topics = Reduce(intersect, lapply(congresses, function(s) unique(d$policy_area[d$session == s])))

Y = lapply(congresses, function(s) {
	ds = d[d$session == s & d$name %in% keep_name & d$policy_area %in% topics, ]
	tab = table(
		factor(ds$name, levels = sort(unique(ds$name))),
		factor(ds$policy_area, levels = sort(topics))
	)
	y = 1 * (matrix(as.numeric(tab), nrow(tab), ncol(tab), dimnames = dimnames(tab)) >= 1)
	names(dimnames(y)) = NULL
	y
})
names(Y) = paste0("congress_", congresses)

# senator table: party and identifier are those of the first congress in the panel
first = roster[roster$name %in% keep_name & !duplicated(roster$name), ]
senators = data.frame(
	name = first$name,
	state = sub("^.*\\[([A-Z]{2})\\]$", "\\1", first$name),
	party = ifelse(first$party == 100, "Democrat", "Republican"),
	icpsr = as.integer(first$legislator),
	first_congress = first$session,
	stringsAsFactors = FALSE
)
senators$last_congress = as.integer(tapply(roster$session, roster$name, max)[senators$name])
senators = senators[order(senators$name), ]
rownames(senators) = NULL

cosponsorship = list(Y = Y, senators = senators)
save(cosponsorship, file = args[2], compress = "xz")
